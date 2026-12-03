"""
Escenario de deformación de la localidad (Unidad 2, práctica 2).

Del campo de deformación a lo que verá la costa:

* nivel relativo del mar después del sismo y terreno que queda bajo un nivel dado;
* perfil fuente → localidad, ancho de la onda inicial frente a la profundidad;
* tiempo de viaje por rayo con c = √(g h);
* modelo lineal de onda larga en 1D a lo largo del perfil (anticipo de la Unidad 3):
  reparto de η0 en dos frentes, polaridad y primer arribo frente a la costa.

El modelo 1D supone una onda plana que viaja a lo largo del perfil: no incluye la
dispersión geométrica en 2D, la refracción lateral ni la inundación (Unidad 4).
"""
import numpy as np

from .fuentes import geo_a_km, km_a_geo
from .superficie import pasos_metros

G = 9.81


# ---------------------------------------------------------------------------
# Bloque A · la costa después del sismo
# ---------------------------------------------------------------------------
def valor_en_punto(lon, lat, campo, lon0, lat0):
    """Interpolación bilineal de un campo de malla regular en un punto."""
    from .analisis import interpolar_malla
    return float(interpolar_malla(lon, lat, campo, np.array([[lon0]]), np.array([[lat0]]))[0, 0])


def area_bajo_nivel(lon, lat, z, uz, niveles):
    """
    Área de terreno emergido (z > 0 antes del sismo) que queda por debajo de cada nivel
    del mar, antes y después de sumar el desplazamiento vertical uz.
    Criterio de «bañera»: no revisa la conexión hidráulica con el mar.
    Devuelve (antes_km2, despues_km2) como arreglos del tamaño de niveles.
    """
    dx, dy = pasos_metros(lon, lat)
    celda = dx * dy / 1e6
    tierra = z > 0
    niveles = np.atleast_1d(niveles).astype(float)
    antes = np.array([np.sum(tierra & (z < n)) * celda for n in niveles])
    despues = np.array([np.sum(tierra & (z + uz < n)) * celda for n in niveles])
    return antes, despues


def uz_en_costa(lon, lat, z, uz):
    """Valores de uz en las celdas de costa (tierra con al menos un vecino en el mar)."""
    tierra = z >= 0
    mar = ~tierra
    vecino_mar = np.zeros_like(tierra)
    vecino_mar[1:, :] |= mar[:-1, :]; vecino_mar[:-1, :] |= mar[1:, :]
    vecino_mar[:, 1:] |= mar[:, :-1]; vecino_mar[:, :-1] |= mar[:, 1:]
    m = tierra & vecino_mar
    return lon[m], lat[m], uz[m]


# ---------------------------------------------------------------------------
# Bloque B · perfil fuente → localidad
# ---------------------------------------------------------------------------
def perfil_hacia(lon0, lat0, lon1, lat1, mas_alla_km=150.0, tierra_km=30.0, ds_km=1.0):
    """
    Perfil recto desde la localidad (lon0, lat0) hacia un punto de la fuente (lon1, lat1).
    s = 0 en la localidad; s < 0 hacia la fuente (mar), s > 0 tierra adentro.
    Se prolonga mas_alla_km más allá del punto de la fuente.
    Devuelve s (km), lon, lat y la distancia localidad–fuente (km).
    """
    e, n = geo_a_km(lon1, lat1, lon0, lat0)
    d = float(np.hypot(e, n))
    if d < 1e-6:
        raise ValueError("La localidad coincide con el punto de la fuente.")
    ue, un = e / d, n / d
    s = np.arange(-(d + mas_alla_km), tierra_km + ds_km / 2, ds_km)
    lon, lat = km_a_geo(-s * ue, -s * un, lon0, lat0)
    return s, lon, lat, d


def elegir_destino(lon, lat, eta, blon, blat, bz, lon0, lat0, fraccion=0.5, n_max=150):
    """
    Punto de la fuente hacia el que se traza el perfil: entre las celdas del mar con
    |η0| ≥ fraccion·max|η0|, la que deja el camino más directo por mar (menos puntos
    de tierra entre la costa de la localidad y la fuente) y, a igualdad, la más cercana.
    Devuelve (lon, lat, puntos_de_tierra_en_el_camino).
    """
    from .analisis import interpolar_malla
    a = np.abs(eta)
    idx = np.argwhere(a >= fraccion * a.max())
    if len(idx) > n_max:
        idx = idx[np.linspace(0, len(idx) - 1, n_max).astype(int)]
    mejor = None
    for i, j in idx:
        try:
            s, plon, plat, d = perfil_hacia(lon0, lat0, lon[i, j], lat[i, j], mas_alla_km=0.0,
                                            tierra_km=0.0, ds_km=2.0)
            zp = interpolar_malla(blon, blat, bz, plon, plat)
            sc, ic = posicion_costa(s, zp)
        except ValueError:
            continue
        tierra = int(np.sum(zp[:ic] >= 0))
        clave = (tierra, d)
        if mejor is None or clave < mejor[0]:
            mejor = (clave, float(lon[i, j]), float(lat[i, j]))
    if mejor is None:
        k = np.unravel_index(np.argmax(a), a.shape)
        return float(lon[k]), float(lat[k]), -1
    return mejor[1], mejor[2], mejor[0][0]


def posicion_costa(s, z):
    """
    Posición (km) de la costa en el perfil: el primer punto en el mar al avanzar
    desde la localidad (s = 0) hacia s negativos. Devuelve (s_costa, índice).
    """
    i0 = int(np.argmin(np.abs(s)))
    if z[i0] < 0:
        return float(s[i0]), i0
    for i in range(i0, -1, -1):
        if z[i] < 0:
            return float(s[i]), i
    raise ValueError("El perfil no encuentra el mar entre la fuente y la localidad.")


def lobulo_principal(s, eta, zona=None):
    """
    Lóbulo de mayor |η0| en el perfil: posición del extremo, signo, límites (cruces por
    cero o el 5 % del extremo) y ancho (km). zona: máscara de puntos a considerar.
    """
    e = np.where(zona, eta, 0.0) if zona is not None else np.asarray(eta, float)
    k = int(np.argmax(np.abs(e)))
    ext = e[k]
    sig = np.sign(ext) if ext != 0 else 1.0
    lim = 0.05 * abs(ext)
    i0 = k
    while i0 > 0 and sig * e[i0 - 1] > lim:
        i0 -= 1
    i1 = k
    while i1 < len(e) - 1 and sig * e[i1 + 1] > lim:
        i1 += 1
    return dict(s_extremo=float(s[k]), eta_extremo=float(ext), signo="elevación" if sig > 0 else "depresión",
                s_ini=float(s[i0]), s_fin=float(s[i1]), ancho_km=float(s[i1] - s[i0]), i0=i0, i1=i1, k=k)


def borde_cercano(s, eta, s_costa, fraccion=0.05):
    """Punto del perfil más cercano a la costa donde |η0| supera la fracción de su máximo."""
    mar = s <= s_costa
    a = np.abs(np.where(mar, eta, 0.0))
    if a.max() == 0:
        return None
    idx = np.where(a >= fraccion * a.max())[0]
    return float(s[idx.max()])


def tiempo_de_viaje(s, h, s_ini, s_fin, h_min=10.0):
    """
    Tiempo (s) que tarda una onda larga en recorrer el perfil de s_ini a s_fin:
    t = ∫ ds / √(g h). h en metros (positiva en el mar).
    """
    a, b = sorted((s_ini, s_fin))
    m = (s >= a) & (s <= b)
    if m.sum() < 2:
        return 0.0
    c = np.sqrt(G * np.maximum(h[m], h_min))
    return float(np.trapezoid(1.0 / c, s[m] * 1e3)) if hasattr(np, "trapezoid") else \
        float(np.trapz(1.0 / c, s[m] * 1e3))


# ---------------------------------------------------------------------------
# Modelo lineal de onda larga en 1D (anticipo de la Unidad 3)
# ---------------------------------------------------------------------------
def onda_larga_1d(s_km, h_m, eta0, t_final_s, registros_km=(), h_min=10.0, cfl=0.8,
                  instantes_s=()):
    """
    Ecuaciones lineales de aguas someras en 1D, malla escalonada:
        ∂η/∂t + ∂(h u)/∂x = 0,   ∂u/∂t + g ∂η/∂x = 0
    Condición inicial: η = η0, u = 0 (la deformación es instantánea).
    Extremo de la costa (último punto): pared que refleja. Extremo mar adentro:
    frontera abierta (la onda sale sin reflejarse).

    s_km: posiciones crecientes (km) desde mar adentro hasta la costa.
    h_m: profundidad (m, positiva); se limita a h_min.
    registros_km: posiciones de mareógrafos virtuales.
    instantes_s: tiempos en que se guarda η en todo el perfil.
    Devuelve dict con t, series (una por registro), fotos e info de la malla.
    """
    s_km = np.asarray(s_km, float)
    x = s_km * 1e3
    dx = float(np.mean(np.diff(x)))
    h = np.maximum(np.asarray(h_m, float), h_min)
    eta = np.asarray(eta0, float).copy()
    n = len(eta)
    hf = 0.5 * (h[:-1] + h[1:])                     # profundidad en las caras interiores
    u = np.zeros(n + 1)                              # velocidades en las caras (n + 1)
    c_max = np.sqrt(G * h.max())
    dt = cfl * dx / c_max
    pasos = int(np.ceil(t_final_s / dt))
    idx_reg = [int(np.argmin(np.abs(s_km - r))) for r in registros_km]
    t = np.arange(pasos + 1) * dt
    series = np.zeros((len(idx_reg), pasos + 1))
    series[:, 0] = eta[idx_reg] if idx_reg else 0
    instantes = sorted(instantes_s)
    fotos, j = {}, 0
    if instantes and instantes[0] <= 0:
        fotos[0.0] = eta.copy(); j = 1
    c0 = np.sqrt(G * h[0])
    for p in range(1, pasos + 1):
        u[1:-1] -= dt * G * (eta[1:] - eta[:-1]) / dx
        u[0] = -np.sqrt(G / h[0]) * eta[0]           # radiación hacia mar adentro
        u[-1] = 0.0                                  # pared en la costa
        flujo = np.empty(n + 1)
        flujo[1:-1] = hf * u[1:-1]
        flujo[0] = h[0] * u[0]
        flujo[-1] = 0.0
        eta -= dt * (flujo[1:] - flujo[:-1]) / dx
        if idx_reg:
            series[:, p] = eta[idx_reg]
        while j < len(instantes) and t[p] >= instantes[j]:
            fotos[float(instantes[j])] = eta.copy(); j += 1
    return dict(t=t, series=series, fotos=fotos, dt=dt, dx=dx, c_max=c_max, s=s_km, h=h,
                registros=[float(s_km[i]) for i in idx_reg])


def primer_arribo(t, serie, umbral_m=0.02, fraccion=0.05):
    """
    Primer instante en que |η| supera max(umbral_m, fraccion·max|η|) y signo de esa
    primera excursión ('sube' o 'baja'). Devuelve (t_arribo_s, polaridad, eta_max, eta_min).
    """
    a = np.abs(serie)
    lim = max(umbral_m, fraccion * float(a.max()))
    k = np.where(a >= lim)[0]
    if len(k) == 0:
        return None, "sin señal", float(serie.max()), float(serie.min())
    i = int(k[0])
    # signo de la primera excursión: se mira el extremo antes del siguiente cruce por cero
    j = i
    while j < len(serie) - 1 and np.sign(serie[j + 1]) == np.sign(serie[i]):
        j += 1
    trozo = serie[i:j + 1]
    signo = "sube" if trozo[np.argmax(np.abs(trozo))] > 0 else "baja"
    return float(t[i]), signo, float(serie.max()), float(serie.min())


# ---------------------------------------------------------------------------
# Escenario completo de una localidad (para comparar dos eventos)
# ---------------------------------------------------------------------------
def calcular_escenario(evento, localidad, raiz_datos, fuente="falla finita", mu_somero=10e9,
                       mu_profundo=40e9, z1=5.0, z2=20.0, paso=1 / 30, nu=0.25, pleamar_m=None,
                       archivo_campos="", destino=None, niveles=None, instantes_s=(0, 120, 300, 600, 1200)):
    """
    Corre toda la cadena de la práctica para un evento y una localidad y devuelve un
    diccionario con los campos, el perfil, el modelo 1D y un resumen de cifras.
    """
    import os
    from . import datos as _datos
    from .eventos import LOCALIDADES, EVENTOS
    from .analisis import malla, interpolar_malla
    from .superficie import aporte_horizontal, filtro_kajiura
    from .fuentes import reescalar_por_rigidez

    if localidad not in LOCALIDADES[evento]:
        raise ValueError(f"'{localidad}' no es una localidad de {evento}. Opciones: {list(LOCALIDADES[evento])}")
    la0, lo0 = LOCALIDADES[evento][localidad]
    D = _datos.cargar_evento(evento, raiz_datos)
    meta, ff = D["meta"], D["falla_finita"]
    blon, blat, bz = D["batimetria"]
    if ff is None:
        raise RuntimeError(f"{evento} no tiene falla finita en el repositorio.")
    F = ff if fuente == "falla finita" else reescalar_por_rigidez(
        ff, mu_somero=mu_somero, mu_profundo=mu_profundo, z1=z1, z2=z2)

    # campos regionales
    if archivo_campos:
        c = np.load(archivo_campos)
        lon, lat, z, uz, eta0 = c["lon"], c["lat"], c["z_topo"], c["uz"], c["eta0"]
    else:
        ext = F.extension(1.5)
        ext = (min(ext[0], lo0 - 0.5), max(ext[1], lo0 + 0.5), min(ext[2], la0 - 0.5), max(ext[3], la0 + 0.5))
        reg = (max(ext[0], blon.min()), min(ext[1], blon.max()), max(ext[2], blat.min()), min(ext[3], blat.max()))
        lon, lat = malla(reg, paso)
        z = interpolar_malla(blon, blat, bz, lon, lat)
        ue, un, uz = F.desplazamiento(lon, lat, nu)
        eta0 = filtro_kajiura(uz + aporte_horizontal(ue, un, lon, lat, z), z, lon, lat)

    # Bloque A
    uz_loc = float(F.desplazamiento(np.array([[lo0]]), np.array([[la0]]), nu)[2][0, 0])
    clon, clat, cz = _datos.leer_batimetria(os.path.join(D["carpeta"], meta["batimetria_costa"][localidad]))
    cuz = F.desplazamiento(clon, clat, nu)[2]
    klon, klat, kuz = uz_en_costa(clon, clat, cz, cuz)
    e, n = geo_a_km(lon, lat, lo0, la0)
    cero = np.abs(uz) < 0.02 * np.abs(uz).max()
    d_bisagra = float(np.hypot(e, n)[cero].min()) if cero.any() else float("nan")
    niveles = np.round(np.arange(0, 3.01, 0.1), 2) if niveles is None else np.asarray(niveles, float)
    if pleamar_m is not None:
        niveles = np.unique(np.append(niveles, float(pleamar_m)))
    a_antes, a_desp = area_bajo_nivel(clon, clat, cz, cuz, niveles)

    # Bloque B
    if destino is None:
        dlo, dla, tierra = elegir_destino(lon, lat, eta0, blon, blat, bz, lo0, la0)
    else:
        (dlo, dla), tierra = destino, -1
    s, plon, plat, d_fuente = perfil_hacia(lo0, la0, dlo, dla, mas_alla_km=150, tierra_km=30)
    zp = interpolar_malla(blon, blat, bz, plon, plat)
    ep = np.nan_to_num(interpolar_malla(lon, lat, eta0, plon, plat))
    up = np.nan_to_num(interpolar_malla(lon, lat, uz, plon, plat))
    s_costa, i_costa = posicion_costa(s, zp)
    sm, hm = s[:i_costa + 1], -zp[:i_costa + 1]
    em = np.where(hm > 0, ep[:i_costa + 1], 0.0)
    lob = lobulo_principal(sm, em)
    h_lob = float(np.mean(np.maximum(hm[lob["i0"]:lob["i1"] + 1], 1.0)))
    lam = 2 * lob["ancho_km"]
    i50 = int(np.where(hm >= 50)[0].max())
    s50 = float(sm[i50])
    t_borde = tiempo_de_viaje(sm, hm, lob["s_fin"], s50) if lob["s_fin"] < s50 else 0.0
    t_pico = tiempo_de_viaje(sm, hm, lob["s_extremo"], s50) if lob["s_extremo"] < s50 else 0.0
    k = sm >= lob["s_extremo"]
    t_acum = np.full_like(sm, np.nan)
    t_acum[k] = [tiempo_de_viaje(sm, hm, lob["s_extremo"], x) for x in sm[k]]
    t_final = float(min(3 * 3600, max(t_pico, t_borde) + 3600))
    mod = onda_larga_1d(sm, hm, em, t_final, registros_km=[s50], instantes_s=instantes_s)
    uz50 = float(up[i50])
    serie = mod["series"][0] - uz50
    t_arr, pol, _, _ = primer_arribo(mod["t"], serie - serie[0])
    t_sub = float(mod["t"][np.argmax(serie)])
    sub = float(serie.max())

    r = F.resumen()
    pleamar_ok = pleamar_m is not None
    resumen = dict(
        evento=evento, localidad=localidad, tipo=EVENTOS[evento]["tipo"], fuente=fuente, id_usgs=meta["id_usgs"],
        Mw=round(F.mw(), 2), slip_max_m=round(r["slip_max_m"], 1), prof_centroide_km=round(r["centroide_prof_km"], 1),
        eta0_max_m=round(float(eta0.max()), 2), eta0_min_m=round(float(eta0.min()), 2),
        uz_localidad_m=round(uz_loc, 3), cambio_nivel_relativo_m=round(-uz_loc, 3),
        uz_costa_min_m=round(float(kuz.min()), 2), uz_costa_max_m=round(float(kuz.max()), 2),
        fraccion_costa_que_baja=round(float(np.mean(kuz < 0)), 2), distancia_bisagra_km=round(d_bisagra, 1),
        pleamar_m=pleamar_m,
        area_bajo_pleamar_antes_km2=round(float(a_antes[niveles == float(pleamar_m)][0]), 2) if pleamar_ok else None,
        area_bajo_pleamar_despues_km2=round(float(a_desp[niveles == float(pleamar_m)][0]), 2) if pleamar_ok else None,
        distancia_fuente_km=round(d_fuente), lobulo=lob["signo"], lambda_km=round(lam), h_lobulo_m=round(h_lob),
        lambda_sobre_h=round(lam * 1e3 / h_lob), celeridad_kmh=round(np.sqrt(G * h_lob) * 3.6),
        dist_isobata50_costa_km=round(s_costa - s50, 1),
        t_rayo_borde_min=round(t_borde / 60, 1), t_rayo_extremo_min=round(t_pico / 60, 1),
        t_primer_movimiento_min=round(t_arr / 60, 1) if t_arr is not None else None,
        mar_primero={"baja": "se retira", "sube": "sube"}.get(pol, pol),
        subida_max_m=round(sub, 2), t_subida_max_min=round(t_sub / 60, 1) if sub > 0.05 else None,
        retiro_max_m=round(float(serie.min()), 2), uz_mareografo_m=round(uz50, 3),
        subida_sobre_eta0=round(sub / float(eta0.max()), 2) if eta0.max() > 0 else None,
    )
    return dict(resumen=resumen, meta=meta, F=F, loc=(lo0, la0),
                lon=lon, lat=lat, z=z, uz=uz, eta0=eta0,
                clon=clon, clat=clat, cz=cz, cuz=cuz, costa=(klon, klat, kuz),
                niveles=niveles, a_antes=a_antes, a_desp=a_desp,
                s=s, plon=plon, plat=plat, zp=zp, ep=ep, up=up, s_costa=s_costa, sm=sm, hm=hm, em=em,
                lob=lob, s50=s50, t_acum=t_acum, mod=mod, serie=serie, carpeta=D["carpeta"], destino=(dlo, dla))
