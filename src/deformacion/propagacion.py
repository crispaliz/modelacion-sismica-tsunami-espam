"""
Fundamentos de la propagación del tsunami (Unidad 3, prácticas 3.1 a 3.4).

Fórmulas que el estudiante resuelve a mano (celeridad, tiempo de arribo por tramos,
refracción, ley de Green, dispersión y run-up en una playa ideal), verificación de sus
respuestas y figuras para interpretarlas. Los datos de cada evento y localidad están en
datos/practica3_valores.json; el docente los prepara con `calcular`.

No simula la propagación ni la inundación: eso corresponde a la Unidad 4.
"""
import os

import numpy as np

from . import comparar as cmp, datos
from .analisis import interpolar_malla
from .escenario import G
from .fuentes import geo_a_km, km_a_geo

H_FIN = 10.0            # m: isóbata donde termina el tiempo de viaje
H_REF = 50.0            # m: isóbata donde se compara la altura (igual que en la Práctica 2)
CLASES = ((3000, np.inf), (1000, 3000), (200, 1000), (50, 200), (20, 50), (0, 20))
FUENTES_HIPOTETICAS = {
    "Deslizamiento submarino": dict(lam_km=10.0, A0=5.0),
    "Colapso volcánico": dict(lam_km=4.0, A0=10.0),
}


# ---------------------------------------------------------------------------
# Fórmulas (las mismas que se usan a mano)
# ---------------------------------------------------------------------------
def celeridad(h):
    """Onda larga: c = √(g h), en m/s."""
    return np.sqrt(G * np.asarray(h, float))


def celeridad_completa(lam_m, h):
    """Relación de dispersión lineal: c = √((g/k) tanh(k h)), con k = 2π/λ."""
    k = 2 * np.pi / lam_m
    return float(np.sqrt(G / k * np.tanh(k * h)))


def green(A0, h0, h, Kr=1.0):
    """A = A0 (h0/h)^(1/4) Kr."""
    return A0 * (h0 / h) ** 0.25 * Kr


def profundidad_limite(A0, h0, Kr=1.0, limite=0.1):
    """Profundidad en la que A/h llega al límite si se sigue la ley de Green."""
    return (A0 * Kr * h0 ** 0.25 / limite) ** 0.8


def dispersion(h, L_m, lam_m):
    """τ = 6 h² L / λ³ (Glimsdal et al., 2013)."""
    return 6 * h ** 2 * L_m / lam_m ** 3


def runup_solitaria(H, d, tan_beta):
    """
    Onda solitaria (Synolakis, 1986, 1987). Devuelve (R, rompe, H/d límite).
    La ley con rotura se midió en playas de pendiente cercana a 1:20.
    """
    lim = 0.82 * tan_beta ** (10 / 9)
    rompe = H / d > lim
    R = 0.918 * d * (H / d) ** 0.606 if rompe else 2.831 * d * np.sqrt(1 / tan_beta) * (H / d) ** 1.25
    return float(R), bool(rompe), float(lim)


# ---------------------------------------------------------------------------
# Ruta más rápida
# ---------------------------------------------------------------------------
def _vecinos():
    v = [(0, 1), (1, 0), (1, 1), (1, -1), (1, 2), (2, 1), (1, -2), (2, -1),
         (1, 3), (3, 1), (2, 3), (3, 2), (1, -3), (3, -1), (2, -3), (3, -2)]
    return v


def _corrido(a, di, dj):
    """Pares (origen, destino) de un arreglo para el salto (di, dj), di ≥ 0."""
    n, m = a.shape
    j0, j1 = max(0, -dj), min(m, m - dj)
    return a[:n - di, j0:j1], a[di:, j0 + dj:j1 + dj]


def tiempos_minimos(lon, lat, h, i0, j0):
    """
    Tiempo mínimo (s) desde la celda (i0, j0) a todas las celdas de mar, por el camino
    más rápido con c = √(g h) (algoritmo de Dijkstra con 32 direcciones).
    Devuelve (T, predecesores).
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import dijkstra
    mar = h > 0
    lento = np.where(mar, 1.0 / celeridad(np.maximum(h, H_FIN)), np.inf)
    idx = np.arange(h.size).reshape(h.shape)
    dy = abs(lat[1, 0] - lat[0, 0]) * 111.195e3
    dx = abs(lon[0, 1] - lon[0, 0]) * 111.195e3 * np.cos(np.radians(lat))
    filas, cols, pesos = [], [], []
    for di, dj in _vecinos():
        a, b = _corrido(idx, di, dj)
        A, B = a.ravel(), b.ravel()
        ia, ja = np.unravel_index(A, h.shape)
        n = 2 * max(abs(di), abs(dj))
        w = np.zeros(A.size)
        for q in range(n + 1):                     # muestrea el tramo para no saltar tierra
            ii = np.rint(ia + di * q / n).astype(int)
            jj = np.rint(ja + dj * q / n).astype(int)
            w += lento[ii, jj] * (0.5 if q in (0, n) else 1.0) / n
        ok = np.isfinite(w)
        d = np.hypot(di * dy, dj * dx[ia, ja])
        filas.append(A[ok]); cols.append(B[ok]); pesos.append((w * d)[ok])
    M = coo_matrix((np.concatenate(pesos), (np.concatenate(filas), np.concatenate(cols))),
                   shape=(h.size, h.size)).tocsr()
    T, pred = dijkstra(M, directed=False, indices=idx[i0, j0], return_predecessors=True)
    return T.reshape(h.shape), pred


def _camino(pred, k, k0):
    c = [k]
    while c[-1] != k0:
        c.append(pred[c[-1]])
    return np.array(c[::-1])


# ---------------------------------------------------------------------------
# Rayos
# ---------------------------------------------------------------------------
def trazar_rayos(lon, lat, h, origen, destino, ancho_km=300.0, sep_km=5.0, suaviza_km=8.0, ds_km=1.0,
                 h_min=H_REF):
    """
    Rayos de un frente recto que pasa por el origen y avanza hacia el destino.
    La batimetría se suaviza (suaviza_km): una onda de decenas de km no siente los
    detalles más pequeños. Cada rayo termina en la isóbata h_min.
    Devuelve una lista de arreglos (x, y) en km respecto del origen.
    """
    from scipy.ndimage import gaussian_filter, map_coordinates
    lo0, la0 = origen
    px = abs(lon[0, 1] - lon[0, 0]) * 111.195 * np.cos(np.radians(la0))
    py = abs(lat[1, 0] - lat[0, 0]) * 111.195
    hs = gaussian_filter(np.maximum(h, 1.0), (suaviza_km / py, suaviza_km / px))
    lc = 0.5 * np.log(np.maximum(hs, 5.0))                     # ln c + constante
    gy, gx = np.gradient(lc, py, px)
    f0 = lambda x, y: (np.asarray(y) / py + (la0 - lat[0, 0]) / (lat[1, 0] - lat[0, 0]),
                       np.asarray(x) / px + (lo0 - lon[0, 0]) / (lon[0, 1] - lon[0, 0]))
    en = lambda C, x, y: map_coordinates(C, f0(x, y), order=1, mode="nearest")
    ex, ey = geo_a_km(destino[0], destino[1], lo0, la0)
    th0 = np.arctan2(ey, ex)
    q = np.arange(-ancho_km / 2, ancho_km / 2 + 0.1, sep_km)
    x, y = -np.sin(th0) * q, np.cos(th0) * q
    th = np.full(q.size, th0)
    vivos = en(np.asarray(h, float), x, y) > h_min
    X, Y, TH = [x], [y], [th]
    pasos = int(2.5 * np.hypot(ex, ey) / ds_km + 250)
    fin = np.where(vivos, pasos, 0)
    ny, nx = h.shape
    for p in range(1, pasos + 1):
        dth = lambda a, b, t: np.sin(t) * en(gx, a, b) - np.cos(t) * en(gy, a, b)
        k1 = dth(x, y, th)
        tm = th + 0.5 * ds_km * k1
        xm, ym = x + 0.5 * ds_km * np.cos(th), y + 0.5 * ds_km * np.sin(th)
        k2 = dth(xm, ym, tm)
        x = np.where(vivos, x + ds_km * np.cos(tm), x)
        y = np.where(vivos, y + ds_km * np.sin(tm), y)
        th = np.where(vivos, th + ds_km * k2, th)
        X.append(x); Y.append(y); TH.append(th)
        fi, fj = f0(x, y)
        fuera = (fi < 1) | (fj < 1) | (fi > ny - 2) | (fj > nx - 2)
        cae = vivos & ((en(np.asarray(h, float), x, y) <= h_min) | fuera)
        fin[cae] = np.where(fuera[cae], -p, p)                  # negativo: salió del mapa
        vivos = vivos & ~cae
        if not vivos.any():
            break
    X, Y, TH = np.array(X), np.array(Y), np.array(TH)
    fin[vivos] = -(len(X) - 1)
    return dict(X=X, Y=Y, TH=TH, fin=fin, q=q, th0=th0, sep=sep_km)


def tubo_de_rayos(R, destino_km, radio_km=40.0):
    """
    Tubo de rayos que llega a la costa a menos de radio_km de la localidad.
    b0: ancho del tubo en el frente inicial; b: ancho al llegar, perpendicular a los
    rayos. Kr = √(b0/b): mayor que 1 si los rayos se juntan.
    """
    n = np.abs(R["fin"]); j = np.arange(n.size)
    x, y, th = R["X"][n, j], R["Y"][n, j], R["TH"][n, j]
    llega = (R["fin"] > 0) & (np.hypot(x - destino_km[0], y - destino_km[1]) <= radio_km)
    if llega.sum() < 3:
        return dict(b0=np.nan, b=np.nan, Kr=1.0, n=int(llega.sum()), llega=llega, giro=np.nan)
    tm = np.arctan2(np.sin(th[llega]).mean(), np.cos(th[llega]).mean())
    v = -np.sin(tm) * x[llega] + np.cos(tm) * y[llega]
    b0, b = R["sep"] * llega.sum(), float(np.ptp(v)) + R["sep"]
    giro = np.degrees(np.angle(np.exp(1j * (tm - R["th0"]))))
    return dict(b0=float(b0), b=b, Kr=float(np.sqrt(b0 / b)), n=int(llega.sum()), llega=llega, giro=float(giro))


def pendiente_costera(clon, clat, cz, lon0, lat0, h=H_REF, radio_km=5.0):
    """
    Distancia típica (km) entre la orilla y la isóbata h, y tanβ = h / distancia: mediana
    de las celdas de orilla a menos de radio_km de la localidad (al menos las 5 más
    cercanas). No baja de 0,5 km, el tamaño de la celda de 15″.
    """
    e, n = geo_a_km(clon, clat, lon0, lat0)
    mar = cz < 0
    vecina = np.zeros_like(mar)
    vecina[1:] |= ~mar[:-1]; vecina[:-1] |= ~mar[1:]
    vecina[:, 1:] |= ~mar[:, :-1]; vecina[:, :-1] |= ~mar[:, 1:]
    orilla = mar & vecina
    eo, no = e[orilla], n[orilla]
    d = np.hypot(eo, no)
    q = np.argsort(d)[:max(5, int((d <= radio_km).sum()))]
    hondo = cz <= -h
    eh, nh = e[hondo], n[hondo]
    dist = [np.hypot(eh - x, nh - y).min() for x, y in zip(eo[q], no[q])]
    dist = max(0.5, float(np.median(dist)))
    return dist, h / (dist * 1e3)


# ---------------------------------------------------------------------------
# Escenario completo
# ---------------------------------------------------------------------------
def calcular(raiz, evento, localidad, **kw):
    """Uso docente: obtiene los datos de la práctica 3 de un evento y una localidad."""
    A = cmp.calcular(raiz, evento, localidad, **kw)
    blon, blat, bz = datos.cargar_evento(evento, raiz)["batimetria"]
    k = A["_lob"]["k"]
    lo0, la0 = float(A["_plon"][k]), float(A["_plat"][k])
    lo1, la1 = A["lon"], A["lat"]
    # recorte de la malla alrededor del recorrido
    m = 1.5
    f = (blat[:, 0] >= min(la0, la1) - m) & (blat[:, 0] <= max(la0, la1) + m)
    c = (blon[0] >= min(lo0, lo1) - m) & (blon[0] <= max(lo0, lo1) + m)
    lon, lat, h = blon[np.ix_(f, c)], blat[np.ix_(f, c)], -bz[np.ix_(f, c)]
    ex, ey = geo_a_km(lon, lat, lo0, la0)
    do = np.where(h > 0, np.hypot(ex, ey), np.inf)
    i0, j0 = np.unravel_index(np.argmin(do), do.shape)
    T, pred = tiempos_minimos(lon, lat, h, i0, j0)
    el, nl = geo_a_km(lon, lat, lo1, la1)
    dl = np.where((h >= H_FIN) & np.isfinite(T), np.hypot(el, nl), np.inf)
    i1, j1 = np.unravel_index(np.argmin(dl), dl.shape)
    cam = _camino(pred, i1 * h.shape[1] + j1, i0 * h.shape[1] + j0)
    rlon, rlat = lon.ravel()[cam], lat.ravel()[cam]
    # ruta remuestreada cada 0,5 km
    er, nr = geo_a_km(rlon, rlat, lo0, la0)
    s = np.concatenate([[0], np.cumsum(np.hypot(np.diff(er), np.diff(nr)))])
    ss = np.linspace(0, s[-1], max(int(s[-1] / 0.5), 2) + 1)
    slon, slat = np.interp(ss, s, rlon), np.interp(ss, s, rlat)
    hs = np.maximum(interpolar_malla(lon, lat, h, slon, slat), H_FIN)
    ds = np.diff(ss) * 1e3
    hm = 0.5 * (hs[1:] + hs[:-1])
    dt = ds / celeridad(hm)
    t_acum = np.concatenate([[0], np.cumsum(dt)])
    tramos = []
    for a, b in CLASES:
        q = (hm >= a) & (hm < b)
        if ds[q].sum() >= 500:
            L, hh = ds[q].sum() / 1e3, float((hm[q] * ds[q]).sum() / ds[q].sum())
            tramos.append(dict(rango=f"más de {a} m" if np.isinf(b) else f"{max(a, int(H_FIN))} a {b} m",
                               L_km=round(L, 1), h_m=int(round(hh)), t_min=float(dt[q].sum() / 60)))
    L_tot = float(ss[-1])

    lam, h0 = A["lam"], A["h_lob"]
    A0 = abs(A["eta_lob"]) / 2
    c0 = float(celeridad(h0))
    T0 = lam * 1e3 / c0
    # si la onda nace en aguas someras (Pedernales), los rayos se siguen hasta más cerca de la costa
    R = trazar_rayos(blon, blat, -bz, (lo0, la0), (lo1, la1),
                     h_min=H_REF if h[i0, j0] > 2 * H_REF else 15.0)
    tubo = tubo_de_rayos(R, geo_a_km(lo1, la1, lo0, la0))
    # datos redondeados: con ellos se resuelve a mano y se verifica
    D = dict(lam_km=round(lam), h0_m=int(round(h0, -1)), A0_m=round(A0, 2), L_km=round(L_tot),
             b0_km=round(tubo["b0"]), b_km=round(tubo["b"]))
    dist, tb = pendiente_costera(A["_clon"], A["_clat"], A["_cz"], lo1, la1)
    D.update(dist50_km=round(dist, 1))
    r = dict(evento=evento, localidad=localidad, etiqueta=f"{evento} · {localidad}", A=A, datos=D,
             tramos=tramos, t_ruta_min=float(t_acum[-1] / 60), origen=(lo0, la0), loc=(lo1, la1),
             lon=lon, lat=lat, h=h, T=T, ruta=(slon, slat), s=ss, hs=hs, t_acum=t_acum,
             fin=(float(rlon[-1]), float(rlat[-1])), rayos=R, tubo=tubo)
    r["sol"] = resolver(D, tramos)
    return r


def resolver(D, tramos):
    """Solución de las partes 1 a 3 con los datos redondeados de la ficha."""
    h0, lam, A0 = D["h0_m"], D["lam_km"] * 1e3, D["A0_m"]
    c0 = float(celeridad(h0))
    T_s = lam / c0
    t = [x["L_km"] * 1e3 / float(celeridad(x["h_m"])) / 60 for x in tramos]
    L = sum(x["L_km"] for x in tramos)
    hmed = sum(x["L_km"] * x["h_m"] for x in tramos) / L
    Kr = float(np.sqrt(D["b0_km"] / D["b_km"]))
    A50 = float(green(A0, h0, H_REF, Kr))
    tb = H_REF / (D["dist50_km"] * 1e3)
    Rs, rompe, lim = runup_solitaria(A50, H_REF, tb)
    s = dict(razon=lam / h0, c0_ms=c0, c0_kmh=c0 * 3.6, T_min=T_s / 60, t_tramos=t, t_total=sum(t),
             h_media=hmed, t_media=L * 1e3 / float(celeridad(hmed)) / 60, Kr=Kr, Ks=(h0 / H_REF) ** 0.25,
             A50=A50, razon_A=A50 / H_REF, h_lim=float(profundidad_limite(A0, h0, Kr)),
             tau=float(dispersion(h0, D["L_km"] * 1e3, lam)), tan_beta=tb, R_sol=Rs, rompe=rompe, lim=lim)
    q = (A50 / H_REF) / lim
    s["R_alt"] = None
    if abs(q - 1) < 0.05:
        s["R_alt"] = float(2.831 * H_REF * np.sqrt(1 / tb) * (A50 / H_REF) ** 1.25 if rompe
                           else 0.918 * H_REF * (A50 / H_REF) ** 0.606)
    s["hip"] = {n: dict(razon=v["lam_km"] * 1e3 / h0, tau=float(dispersion(h0, D["L_km"] * 1e3, v["lam_km"] * 1e3)),
                        c=celeridad_completa(v["lam_km"] * 1e3, h0), **v)
                for n, v in FUENTES_HIPOTETICAS.items()}
    return s


# ---------------------------------------------------------------------------
# Tablas, verificación y lecturas para el cuaderno
# ---------------------------------------------------------------------------
# Segundo caso de la Parte 4: contrasta con el evento del grupo
CONTRASTE = {
    "Maule 2010": ("Nicaragua 1992", "Masachapa"), "Tohoku 2011": ("Illapel 2015", "Tongoy"),
    "Mentawai 2010": ("Camaná 2001", "Mollendo"), "Pedernales 2016": ("Samoa 2009", "Lalomanu"),
    "Illapel 2015": ("Pedernales 2016", "Pedernales"), "Iquique 2014": ("Nicaragua 1992", "El Tránsito"),
    "Pisco 2007": ("Nicaragua 1992", "San Juan del Sur"), "Camaná 2001": ("Mentawai 2010", "Pagai Selatan, costa oeste"),
    "Nicaragua 1992": ("Pisco 2007", "Pisco"), "Samoa 2009": ("Maule 2010", "Talcahuano"),
    "Océano Índico 2012": ("Maule 2010", "Constitución"),
}

ETIQUETAS = {
    "lam_km": "Longitud de onda en la fuente, λ (km)", "h0_m": "Profundidad media bajo la onda inicial, h₀ (m)",
    "A0_m": "Amplitud de la onda que sale, A₀ = |η₀|/2 (m)", "L_km": "Longitud de la ruta, L (km)",
    "b0_km": "Ancho del tubo de rayos al salir, b₀ (km)", "b_km": "Ancho del tubo de rayos al llegar, b (km)",
    "dist50_km": "Distancia de la orilla a la isóbata de 50 m (km)",
}

# magnitud: (texto, tolerancia relativa, pista)
MAGNITUDES = {
    "razon": ("λ/h₀", 0.05, "conviertan λ a metros antes de dividir"),
    "c0_kmh": ("c₀ (km/h)", 0.05, "c = √(g h) sale en m/s; multipliquen por 3,6"),
    "T_min": ("periodo T (min)", 0.08, "T = λ/c₀, con λ en metros y c₀ en m/s"),
    "t_total": ("tiempo de arribo (min)", 0.08, "calculen un tiempo por tramo y sumen; no usen la profundidad media"),
    "Kr": ("Kr", 0.05, "Kr = √(b₀/b): si los rayos se juntan, es mayor que 1"),
    "A50": ("altura a 50 m (m)", 0.08, "A = A₀ (h₀/50)^(1/4) Kr"),
    "h_lim": ("profundidad donde A/h = 0,1 (m)", 0.12, "igualen A₀ Kr (h₀/h)^(1/4) = 0,1 h y despejen h"),
    "tau": ("τ", 0.15, "τ = 6 h₀² L/λ³, todo en metros"),
    "tan_beta": ("tan β", 0.06, "50 m divididos para la distancia en metros"),
    "R_sol": ("run-up (m)", 0.10, "comprueben primero si rompe: H/d frente a 0,82 (tan β)^(10/9)"),
}


def fmt(v, n=1):
    return f"{v:.{n}f}".replace(".", ",")


def tabla_datos(D, claves):
    import pandas as pd
    return pd.DataFrame([(ETIQUETAS[k], fmt(D[k], 2 if k == "A0_m" else 1 if k == "dist50_km" else 0))
                         for k in claves], columns=["Dato", "Valor"]).set_index("Dato")


def tabla_tramos(tramos):
    import pandas as pd
    return pd.DataFrame([(i + 1, x["rango"], fmt(x["L_km"]), x["h_m"]) for i, x in enumerate(tramos)],
                        columns=["Tramo", "Profundidades", "Longitud L (km)", "Profundidad media h (m)"]).set_index("Tramo")


def verificar(sol, **respuestas):
    """Compara las respuestas del grupo con la solución, sin mostrarla. None = sin responder."""
    import pandas as pd
    filas = []
    for k, v in respuestas.items():
        txt, tol, pista = MAGNITUDES[k]
        if v is None:
            filas.append((txt, "—", "sin responder", ""))
            continue
        ref = sol[k]
        margen = max(tol * abs(ref), 0.0005 if k == "tau" else 0.0)
        ok = abs(float(v) - ref) <= margen
        if k == "R_sol" and sol.get("R_alt") is not None:      # justo en el límite de rotura valen ambas leyes
            ok = ok or abs(float(v) - sol["R_alt"]) <= tol * sol["R_alt"]
        filas.append((txt, str(v).replace(".", ","), "✔ correcto" if ok else "✘ revisen", "" if ok else pista))
    return pd.DataFrame(filas, columns=["Magnitud", "Su valor", "Resultado", "Pista"]).set_index("Magnitud")


def listo(**respuestas):
    """True si el grupo ya respondió todo; las lecturas se muestran solo entonces."""
    return all(v is not None for v in respuestas.values())


def leer_valores(raiz_repo):
    """Datos de los 30 escenarios (datos/practica3_valores.json)."""
    import json
    with open(os.path.join(raiz_repo, "datos", "practica3_valores.json"), encoding="utf-8") as fh:
        return json.load(fh)


def caso(valores, evento, localidad):
    """Datos y solución de un escenario de la tabla."""
    from .eventos import LOCALIDADES
    for v in valores:
        if (v["evento"], v["localidad"]) == (evento, localidad):
            la, lo = LOCALIDADES[evento][localidad]
            return dict(evento=evento, localidad=localidad, etiqueta=f"{evento} · {localidad}",
                        datos=v["datos"], tramos=v["tramos"], avisos=v["avisos"], origen=tuple(v["origen"]),
                        loc=(lo, la), s=np.array(v["perfil"]["s_km"]), hs=np.array(v["perfil"]["h_m"]),
                        sol=resolver(v["datos"], v["tramos"]))
    raise ValueError(f"No hay datos de {evento} · {localidad}. Opciones: "
                     f"{[v['localidad'] for v in valores if v['evento'] == evento]}")


def avisos(r):
    """Qué hace especial a este escenario y qué parte de la teoría queda en duda."""
    s, D = r["sol"], r["datos"]
    a = []
    if r["A"]["eta_lob"] < 0:
        a.append("La onda principal que sale de la fuente es una **depresión**: A₀ es su tamaño, sin el signo.")
    if s["razon"] < 20:
        a.append("λ/h₀ no llega a 20: en la fuente la onda **no cumple del todo** el criterio de onda larga.")
    if s["tau"] > 0.1:
        a.append("τ supera 0,1: la **dispersión** reparte la energía en el camino y la altura real sería menor que la de Green.")
    if s["h_lim"] > H_REF:
        a.append("A/h ya supera 0,1 antes de los 50 m: la altura a 50 m y el run-up son **solo indicativos**.")
    recta = float(np.hypot(*geo_a_km(*r["fin"], *r["origen"])))
    if D["L_km"] > 1.25 * recta:
        a.append("La ruta rodea tierra: la localidad está **protegida** del camino directo. Los rayos llegan a la costa "
                 "expuesta cercana y la altura dentro del refugio depende de la difracción, que aquí no se calcula.")
    if r["tubo"]["n"] < 5:
        a.append("Llegan **pocos rayos** cerca de la localidad y algunos se cruzan: tomen Kr como una aproximación gruesa.")
    if r["A"]["evento"] == "Pedernales 2016":
        a.append("La localidad está **dentro de la zona deformada**: el mar cambia de nivel desde el primer minuto. "
                 "El tiempo calculado es el de la parte más alta de la onda inicial.")
    return a


def lectura_arribo(r):
    s, tr = r["sol"], r["tramos"]
    i = int(np.argmax(s["t_tramos"]))
    L = sum(x["L_km"] for x in tr)
    f = 100 * (1 - s["t_media"] / s["t_total"])
    cierre = ("Los tramos someros pesan más de lo que ocupan." if f >= 5 else
              "Aquí la diferencia es pequeña porque la profundidad cambia poco en la mayor parte de la ruta.")
    return (f"- La onda recorre {fmt(L, 0)} km en **{fmt(s['t_total'], 0)} min**.\n"
            f"- El tramo que más demora es el {i + 1} ({tr[i]['rango']}): tiene el {fmt(100 * tr[i]['L_km'] / L, 0)} % de la "
            f"distancia y el {fmt(100 * s['t_tramos'][i] / s['t_total'], 0)} % del tiempo.\n"
            f"- Con una sola profundidad media ({fmt(s['h_media'], 0)} m) saldrían {fmt(s['t_media'], 0)} min, "
            f"{fmt(f, 0)} % menos. " + cierre)


def lectura_rayos(r):
    s = r["sol"]
    ef = "se **juntan** y concentran energía" if s["Kr"] > 1.05 else \
         "se **separan** y reparten la energía" if s["Kr"] < 0.95 else "llegan **casi con la misma separación**"
    t = f"- En la costa cercana los rayos {ef}: Kr = {fmt(s['Kr'], 2)}.\n"
    mas = "La profundidad pesa más que los rayos" if s["Ks"] > max(s["Kr"], 1 / s["Kr"]) else "Los rayos pesan más que la profundidad"
    return t + f"- {mas} en este caso: (h₀/50)^(1/4) = {fmt(s['Ks'], 2)}."


def lectura_altura(r):
    s = r["sol"]
    t = f"- La onda pasa de {fmt(r['datos']['A0_m'], 2)} m a **{fmt(s['A50'])} m** en la isóbata de 50 m; ahí A/h = {fmt(s['razon_A'], 3)}.\n"
    t += f"- La ley de Green deja de ser confiable cerca de los **{fmt(s['h_lim'], 0)} m** de profundidad, donde A/h llega a 0,1.\n"
    t += f"- τ = {fmt(s['tau'], 4)}: " + ("la dispersión importa." if s["tau"] > 0.1 else "la dispersión es despreciable en este viaje.")
    return t


def lectura_runup(r):
    s = r["sol"]
    t = (f"- Pendiente 1:{fmt(1 / s['tan_beta'], 0)}. H/d = {fmt(s['razon_A'], 3)} frente al límite {fmt(s['lim'], 4)}: "
         f"la onda solitaria **{'rompe' if s['rompe'] else 'no rompe'}** y da R ≈ **{fmt(s['R_sol'])} m**.\n")
    if s["rompe"] and 1 / s["tan_beta"] > 30:
        t += "- La ley con rotura se midió en playas de 1:20; aquí la pendiente es más suave y se usa **fuera de su rango**.\n"
    t += ("- Es la cota en una **playa plana ideal** y con una onda solitaria, más corta que un tsunami real: sirve como orden "
          "de magnitud, no como altura de inundación de la localidad.")
    return t


def tabla_fuentes(r):
    """Sismo frente a un deslizamiento y un colapso volcánico hipotéticos, con la misma ruta."""
    import pandas as pd
    s, D = r["sol"], r["datos"]
    filas = [("Sismo (su evento)", D["lam_km"], D["A0_m"], s["razon"], celeridad_completa(D["lam_km"] * 1e3, D["h0_m"]), s["tau"])]
    filas += [(n + " (hipotético)", v["lam_km"], v["A0"], v["razon"], v["c"], v["tau"]) for n, v in s["hip"].items()]
    return pd.DataFrame([(n, fmt(l, 0), fmt(a, 2), fmt(q), "sí" if q > 20 else "no", fmt(c * 3.6, 0), fmt(t, 3 if t < 1 else 0),
                          "sí" if t > 0.1 else "no") for n, l, a, q, c, t in filas],
                        columns=["Fuente", "λ (km)", "A₀ (m)", "λ/h₀", "¿Onda larga?", "c real (km/h)", "τ", "¿Se dispersa?"]
                        ).set_index("Fuente")


# ---------------------------------------------------------------------------
# Secuencia didáctica: ejemplo resuelto, caso por completar y refuerzo
# ---------------------------------------------------------------------------
# (ejemplo, reemplazo si coincide con el caso del grupo)
_EJEMPLO = (("Iquique 2014", "Iquique"), ("Maule 2010", "Talcahuano"))
_COMPLETAR = (("Illapel 2015", "Coquimbo"), ("Pisco 2007", "Pisco"))
_COMPLETAR_RUNUP = (("Iquique 2014", "Pisagua"), ("Camaná 2001", "Atico"))


def casos_de_apoyo(valores, evento, localidad, runup=False):
    """Caso resuelto y caso por completar, siempre distintos del caso del grupo."""
    elige = lambda par: par[1] if par[0] == (evento, localidad) else par[0]
    return caso(valores, *elige(_EJEMPLO)), caso(valores, *elige(_COMPLETAR_RUNUP if runup else _COMPLETAR))


def pasos_arribo(r):
    """Pasos (qué se busca, cálculo, por qué) del tiempo de arribo."""
    D, s = r["datos"], r["sol"]
    p = [("¿Es onda larga?", f"λ/h₀ = {D['lam_km'] * 1000} / {D['h0_m']} = **{fmt(s['razon'], 0)}**",
          "Va primero porque decide si se puede usar c = √(g h). λ y h₀ deben estar en la misma unidad. "
          + ("Es mayor que 20: sí se puede." if s["razon"] > 20 else "No llega a 20: la fórmula es solo aproximada.")),
         ("Celeridad en la fuente", f"c₀ = √(9,81 × {D['h0_m']}) = {fmt(s['c0_ms'])} m/s = **{fmt(s['c0_kmh'], 0)} km/h**",
          "En una onda larga solo cuenta la profundidad, no la altura de la onda. Para pasar a km/h se multiplica por 3,6."),
         ("Periodo", f"T = {D['lam_km'] * 1000} / {fmt(s['c0_ms'])} = {fmt(s['T_min'] * 60, 0)} s = **{fmt(s['T_min'])} min**",
          "Es lo que tarda en pasar una onda completa. Se conserva en el viaje; lo que se acorta es λ.")]
    for i, (x, t) in enumerate(zip(r["tramos"], s["t_tramos"]), 1):
        c = float(celeridad(x["h_m"]))
        p.append((f"Tramo {i}", f"c = √(9,81 × {x['h_m']}) = {fmt(c)} m/s; t = {fmt(x['L_km'] * 1000, 0)} / {fmt(c)} = {fmt(t)} min",
                  "Cada tramo tiene su propia celeridad, por eso se calcula aparte." if i == 1 else
                  "Compare su longitud con los minutos que consume." if i == len(r["tramos"]) else "Mismo cálculo con otra profundidad."))
    p.append(("Tiempo de arribo", f"{' + '.join(fmt(t) for t in s['t_tramos'])} = **{fmt(s['t_total'])} min**",
              "Se suman tiempos. Promediar primero las profundidades esconde los tramos lentos."))
    return p


def pasos_altura(r):
    """Pasos de la altura a 50 m y de los límites de la teoría."""
    D, s = r["datos"], r["sol"]
    junta = "Los rayos se juntan: Kr > 1 y la onda crece." if s["Kr"] > 1 else "Los rayos se separan: Kr < 1 y la onda pierde altura."
    return [
        ("Efecto de los rayos", f"Kr = √({D['b0_km']} / {D['b_km']}) = **{fmt(s['Kr'], 2)}**",
         "Entre dos rayos viaja la misma energía. " + junta),
        ("Efecto de la profundidad", f"({D['h0_m']} / 50)^(1/4) = **{fmt(s['Ks'], 2)}**",
         "Al frenar, la onda se comprime y crece. La raíz cuarta hace que crezca despacio."),
        ("Altura a 50 m", f"A = {fmt(D['A0_m'], 2)} × {fmt(s['Ks'], 2)} × {fmt(s['Kr'], 2)} = **{fmt(s['A50'], 2)} m**",
         "Los dos efectos se multiplican porque actúan a la vez."),
        ("¿Hasta dónde vale Green?", f"h = (A₀ Kr h₀^(1/4) / 0,1)^(4/5) = **{fmt(s['h_lim'], 0)} m**",
         "Sale de igualar A(h) = 0,1 h. En aguas menos profundas la onda ya no es pequeña frente a h. "
         + ("Está por debajo de 50 m: la altura calculada es confiable." if s["h_lim"] < H_REF else
            "Está por encima de 50 m: la altura calculada es solo indicativa.")),
        ("¿Importa la dispersión?", f"τ = 6 × {D['h0_m']}² × {D['L_km'] * 1000} / {D['lam_km'] * 1000}³ = **{fmt(s['tau'], 4)}**",
         "Todo en metros. " + ("Es menor que 0,1: se puede ignorar." if s["tau"] < 0.1 else "Supera 0,1: Green sobrestima la altura.")),
    ]


def pasos_runup(r):
    """Pasos del run-up en una playa ideal, con la altura a 50 m como dato."""
    D, s = r["datos"], r["sol"]
    q, tb = s["razon_A"], s["tan_beta"]
    if s["rompe"]:
        ley = f"R = 0,918 × 50 × {fmt(q, 4)}^0,606 = **{fmt(s['R_sol'])} m**"
    else:
        ley = f"R = 2,831 × 50 × √(1 / {fmt(tb, 4)}) × {fmt(q, 4)}^(5/4) = **{fmt(s['R_sol'])} m**"
    return [
        ("Pendiente", f"tan β = 50 / {fmt(D['dist50_km'] * 1000, 0)} = **{fmt(tb, 4)}** (1:{fmt(1 / tb, 0)})",
         "Se reemplaza el fondo real por una playa plana entre la isóbata de 50 m y la orilla."),
        ("Altura relativa", f"H/d = {fmt(s['A50'], 2)} / 50 = **{fmt(q, 4)}**", "La rotura depende de H comparada con d, no de H sola."),
        ("Límite de rotura", f"0,82 × {fmt(tb, 4)}^(10/9) = **{fmt(s['lim'], 4)}**",
         "Una playa más suave tiene un límite más bajo: la onda rompe antes."),
        ("¿Rompe?", f"{fmt(q, 4)} {'>' if s['rompe'] else '<'} {fmt(s['lim'], 4)}: **{'sí' if s['rompe'] else 'no'} rompe**",
         "Este paso elige la fórmula. Saltarlo es el error más frecuente."),
        ("Run-up", ley, "Al romper se pierde energía, por eso se usa la ley con rotura." if s["rompe"] else
         "Sin rotura la onda conserva su energía y la pendiente entra en la fórmula."),
    ]


def tabla_pasos(pasos, faltan=0):
    """Tabla en Markdown. Los últimos `faltan` pasos quedan en blanco para el grupo."""
    n = len(pasos) - faltan
    f = ["| Paso | Qué se busca | Cálculo | Por qué |", "|---|---|---|---|"]
    for i, (q, c, por) in enumerate(pasos):
        f.append(f"| {i + 1} | {q} | {c} | {por} |" if i < n else f"| {i + 1} | {q} | ✏️ les toca a ustedes | |")
    return "\n".join(f)


# problema: (texto, solución, tolerancia, pista)
REFUERZO = {
    "x_h": ("profundidad media (m)", (300e3 / (25 * 60)) ** 2 / G, 0.05, "calculen primero c = L/t en m/s y despejen h de c = √(g h)"),
    "x_c": ("c con la relación completa (km/h)", celeridad_completa(4e3, 1000.0) * 3.6, 0.05,
            "k = 2π/λ con λ en metros; tanh en radianes"),
    "x_A": ("altura a 50 m (m)", float(green(1.0, 3000.0, 50.0, (40 / 90) ** 0.5)), 0.06, "los rayos se separan: Kr debe salir menor que 1"),
    "x_tau": ("τ", float(dispersion(3000.0, 500e3, 12e3)), 0.08, "todo en metros: L = 500 000 y λ = 12 000"),
    "x_R10": ("run-up en la playa 1:10 (m)", runup_solitaria(2.0, 50.0, 1 / 10)[0], 0.08, "comprueben si rompe con tan β = 0,1"),
    "x_R40": ("run-up en la playa 1:40 (m)", runup_solitaria(2.0, 50.0, 1 / 40)[0], 0.08, "comprueben si rompe con tan β = 0,025"),
}


def comprobar(**respuestas):
    """Revisa los problemas de refuerzo sin mostrar la solución."""
    import pandas as pd
    filas = []
    for k, v in respuestas.items():
        txt, ref, tol, pista = REFUERZO[k]
        if v is None:
            filas.append((txt, "—", "sin responder", ""))
        else:
            ok = abs(float(v) - ref) <= tol * abs(ref)
            filas.append((txt, str(v).replace(".", ","), "✔ correcto" if ok else "✘ revisen", "" if ok else pista))
    return pd.DataFrame(filas, columns=["Magnitud", "Su valor", "Resultado", "Pista"]).set_index("Magnitud")


def guardar_registro(carpeta, sesion, grupo, r, conclusion, *tablas):
    """
    Guarda el verificable de una práctica: respuestas, revisión y conclusión en un CSV.
    Devuelve (ruta, tabla).
    """
    import pandas as pd
    from .eventos import slug
    t = pd.concat(tablas, keys=["Caso por completar", "Caso del grupo"][-len(tablas):], names=["Ejercicio"])
    t = t.drop(columns="Pista").reset_index()
    t.insert(0, "Evento y localidad", r["etiqueta"]); t.insert(0, "Grupo", grupo); t.insert(0, "Práctica", sesion)
    t["Conclusión"] = conclusion
    os.makedirs(carpeta, exist_ok=True)
    ruta = os.path.join(carpeta, f"P{sesion}_{slug(grupo)}_{slug(r['evento'])}_{slug(r['localidad'])}.csv")
    t.to_csv(ruta, index=False, encoding="utf-8-sig")
    return ruta, t


# Resolución con errores de la práctica 3.4: línea -> (¿tiene error?, explicación)
LINEAS = {
    "linea_1": (False, "λ y h₀ están en la misma unidad (km) y 50 > 20: es onda larga."),
    "linea_2": (True, "Promedió la profundidad. Por tramos son 8,7 + 16,0 = 24,7 min: el tramo somero, con la cuarta parte de la distancia, "
                      "consume casi dos tercios del tiempo."),
    "linea_3": (True, "Invirtió el cociente. Kr = √(b₀/b) = √(60/40) = 1,22: si los rayos se juntan, la onda crece."),
    "linea_4": (False, "tan β = 50/2500 = 0,02."),
    "linea_5": (True, "No comprobó la rotura. H/d = 0,034 supera el límite 0,0106: rompe, y R = 0,918 × 50 × 0,034^0,606 = 5,9 m."),
}


def revisar_lineas(**marcas):
    """Compara las marcas del grupo («bien» o «error») y explica cada línea cuando todas están respondidas."""
    if not listo(**marcas):
        return "**Marquen las cinco líneas** con \"bien\" o \"error\"."
    f = ["| Línea | Su marca | Resultado | Explicación |", "|---|---|---|---|"]
    for k, v in marcas.items():
        mal, por = LINEAS[k]
        ok = (str(v).strip().lower() == "error") == mal
        f.append(f"| {k[-1]} | {v} | {'✔' if ok else '✘'} | {por} |")
    return "\n".join(f)


# ---------------------------------------------------------------------------
# Figuras
# ---------------------------------------------------------------------------
AZUL, NARANJA, VERDE = "#1B2A41", "#B04616", "#1C6E7D"


def fig_perfil(r, con_tiempo=False):
    """Perfil del fondo en el recorrido de la onda; con_tiempo agrega los minutos acumulados."""
    import matplotlib.pyplot as plt
    s, h = r["s"], r["hs"]
    f, b = plt.subplots(figsize=(9, 3.8))
    b.fill_between(s, -h, -h.max() * 1.08, color="#CBBFA6")
    b.fill_between(s, 0, -h, color="#CFE0EA")
    b.set_xlabel("Distancia recorrida (km), de la fuente a la costa →"); b.set_ylabel("Profundidad (m)")
    b.set_xlim(0, s[-1]); b.set_ylim(-h.max() * 1.08, h.max() * 0.05)
    if con_tiempo:
        hm = 0.5 * (h[1:] + h[:-1])
        ta = np.concatenate([[0], np.cumsum(np.diff(s) * 1e3 / celeridad(hm))]) / 60
        c = b.twinx(); c.plot(s, ta, color=NARANJA, lw=2.2); c.set_ylim(0, ta[-1] * 1.08)
        c.set_ylabel("Tiempo transcurrido (min)", color=NARANJA)
    b.set_title(f"{r['etiqueta']} · " + ("dónde se gastan los minutos" if con_tiempo else "fondo que recorre la onda"))
    f.tight_layout()
    return f


def fig_rayos(r, raiz_datos):
    """Rayos sobre la batimetría, para interpretar la refracción."""
    import matplotlib.pyplot as plt
    from . import graficos as gr
    lon, lat, z = datos.leer_batimetria(os.path.join(datos.carpeta_evento(r["evento"], raiz_datos), "batimetria_regional.nc"))
    o, l = r["origen"], r["loc"]
    R = trazar_rayos(lon, lat, -z, o, l, h_min=H_REF if r["hs"][0] > 2 * H_REF else 15.0)
    t = tubo_de_rayos(R, geo_a_km(l[0], l[1], *o))
    f, ax = plt.subplots(figsize=(7.5, 6.6))
    ax.pcolormesh(lon, lat, np.where(z < 0, z, np.nan), cmap="Blues_r", vmin=-7000, vmax=1500, shading="auto", rasterized=True)
    ax.contourf(lon, lat, z, levels=[0, 1e5], colors=["#E4DFD3"])
    ax.contour(lon, lat, z, levels=[0], colors="k", linewidths=0.8)
    x, y = np.array([o[0], l[0]]), np.array([o[1], l[1]])
    m = max(np.ptp(x), np.ptp(y)) / 2
    m += max(0.35, 0.3 * m)
    ax.set_xlim(max(x.mean() - m, lon.min()), min(x.mean() + m, lon.max()))
    ax.set_ylim(max(y.mean() - m, lat.min()), min(y.mean() + m, lat.max()))
    ax.autoscale(False)
    for i in range(R["q"].size):
        n = abs(R["fin"][i]) + 1
        a, b = km_a_geo(R["X"][:n, i], R["Y"][:n, i], *o)
        ll = bool(t["llega"][i])
        ax.plot(a, b, color=NARANJA if ll else "0.25", lw=1.5 if ll else 0.6, alpha=1 if ll else 0.6)
    ax.plot(*o, "o", color=NARANJA, ms=8, mec="w", zorder=6)
    ax.plot(*l, "*", color="gold", ms=14, mec="k", zorder=6)
    ax.plot([], [], color=NARANJA, lw=1.5, label="llegan a menos de 40 km de la localidad")
    ax.plot([], [], color="0.25", lw=0.6, label="siguen hacia otras costas")
    ax.legend(loc="best", fontsize=8); ax.set_xlabel("Longitud (°)"); ax.set_ylabel("Latitud (°)")
    gr.aspecto(ax, y)
    ax.set_title(f"{r['etiqueta']}\nRayos: al salir, uno cada {R['sep']:.0f} km")
    f.tight_layout()
    return f


def fig_altura(r):
    import matplotlib.pyplot as plt
    s, D = r["sol"], r["datos"]
    hh = np.geomspace(5, D["h0_m"], 200)
    A = green(D["A0_m"], D["h0_m"], hh, s["Kr"])
    f, ax = plt.subplots(figsize=(8, 4.4))
    ok = hh >= s["h_lim"]
    ax.plot(hh[ok], A[ok], color=VERDE, lw=2.5, label="Green, dentro de su rango")
    ax.plot(hh[~ok], A[~ok], color=NARANJA, lw=2, ls="--", label="Green, fuera de su rango (A/h > 0,1)")
    ax.plot(hh, 0.1 * hh, color="0.5", lw=1, label="A = 0,1 h")
    ax.axvline(H_REF, color=AZUL, lw=0.8, ls=":")
    ax.plot(H_REF, s["A50"], "o", color=AZUL, zorder=5)
    ax.annotate(f"50 m: {fmt(s['A50'])} m", (H_REF, s["A50"]), xytext=(8, 8), textcoords="offset points")
    ax.set_xscale("log"); ax.invert_xaxis(); ax.set_ylim(0, 1.25 * A.max())
    ax.set_xlabel("Profundidad h (m), de la fuente a la costa →"); ax.set_ylabel("Amplitud A (m)")
    ax.legend(fontsize=8, loc="upper left"); ax.set_title(r["etiqueta"]); f.tight_layout()
    return f


def fig_runup(r):
    import matplotlib.pyplot as plt
    s, d = r["sol"], r["datos"]["dist50_km"]
    v = s["R_sol"]
    top = 1.35 * v
    f, ax = plt.subplots(figsize=(9, 4.2))
    x = np.array([-1.05 * d, top / 50 * d])
    ax.fill_between(x, x * 50 / d, -55, color="#CBBFA6"); ax.fill_between([-1.05 * d, 0], [-52.5, 0], 0, color="#CFE0EA")
    ax.plot([-0.02 * d, v / 50 * d], [v, v], color=NARANJA, lw=2.2); ax.plot(v / 50 * d, v, "o", color=NARANJA)
    ax.annotate(f"R = {fmt(v)} m", (0, v), xytext=(-8, 0), textcoords="offset points", ha="right", va="bottom", color=NARANJA)
    ax.set_xlim(x); ax.set_ylim(-55, max(top, 12)); ax.set_xlabel("Distancia a la orilla (km)"); ax.set_ylabel("Cota (m)")
    ax.set_title(f"{r['etiqueta']} · playa ideal 1:{fmt(1 / s['tan_beta'], 0)} (vertical exagerada)"); f.tight_layout()
    return f


def tabla_estimaciones(casos):
    """Hoja de estimaciones a mano: una fila por caso resuelto."""
    import pandas as pd
    filas = []
    for r in casos:
        s = r["sol"]
        lim = []
        if s["razon"] < 20: lim.append("λ/h₀ < 20")
        if s["tau"] > 0.1: lim.append("τ > 0,1")
        if s["h_lim"] > H_REF: lim.append("A/h > 0,1 a los 50 m")
        filas.append((r["etiqueta"], fmt(s["razon"], 0), fmt(s["t_total"], 0), fmt(s["A50"]), fmt(s["R_sol"]),
                      "; ".join(lim) or "dentro de los límites"))
    return pd.DataFrame(filas, columns=["Caso", "λ/h₀", "Arribo (min)", "Altura a 50 m (m)", "Run-up ideal (m)",
                                        "Teoría lineal"]).set_index("Caso")
