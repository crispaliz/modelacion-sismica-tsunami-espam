"""
Comparación de dos escenarios de deformación (Unidad 2, práctica 2).

`calcular` arma el escenario completo de un evento y una localidad (fuente, costa,
marea, perfil, tiempo de viaje y onda larga 1D). Las funciones `fig_*` dibujan los
dos escenarios lado a lado y las funciones `lectura_*` devuelven en Markdown las
pistas que deja cada figura sobre las semejanzas y diferencias entre ambos.
`lectura_guiada` reúne todo en un texto final.
"""
import json
import os

import numpy as np
import matplotlib.pyplot as plt

from . import datos, escenario as esc, graficos as gr
from .analisis import interpolar_malla, malla
from .eventos import EVENTOS, LOCALIDADES, slug
from .fuentes import geo_a_km, reescalar_por_rigidez
from .superficie import aporte_horizontal, filtro_kajiura

COLOR = ("#B04616", "#1C6E7D")
INSTANTES = (0, 120, 300, 600, 1200)


# ---------------------------------------------------------------------------
# Cálculo de un escenario
# ---------------------------------------------------------------------------
def calcular(raiz, evento, localidad, fuente="falla finita", mu_somero=10e9, mu_profundo=40e9,
             z1=5.0, z2=20.0, paso=1 / 30, nu=0.25, pleamar=None, fuente_marea="",
             archivo_campos="", destino=None):
    """Escenario completo de un evento y una localidad. Devuelve un diccionario."""
    if localidad not in LOCALIDADES[evento]:
        raise ValueError(f"'{localidad}' no es una localidad de {evento}. Opciones: {list(LOCALIDADES[evento])}")
    lat0, lon0 = LOCALIDADES[evento][localidad]
    D = datos.cargar_evento(evento, raiz)
    meta, FF = D["meta"], D["falla_finita"]
    blon, blat, bz = D["batimetria"]
    F = FF if fuente == "falla finita" else reescalar_por_rigidez(
        FF, mu_somero=mu_somero, mu_profundo=mu_profundo, z1=z1, z2=z2)

    # Fuente: uz y η0 en la malla regional
    if archivo_campos:
        c = np.load(archivo_campos)
        lon, lat, z, uz, eta0 = c["lon"], c["lat"], c["z_topo"], c["uz"], c["eta0"]
    else:
        e = F.extension(1.5)
        e = (min(e[0], lon0 - 0.5), max(e[1], lon0 + 0.5), min(e[2], lat0 - 0.5), max(e[3], lat0 + 0.5))
        reg = (max(e[0], blon.min()), min(e[1], blon.max()), max(e[2], blat.min()), min(e[3], blat.max()))
        lon, lat = malla(reg, paso)
        z = interpolar_malla(blon, blat, bz, lon, lat)
        ue, un, uz = F.desplazamiento(lon, lat, nu)
        eta0 = filtro_kajiura(uz + aporte_horizontal(ue, un, lon, lat, z), z, lon, lat)
    dx_km, dy_km = np.gradient(lon)[1] * 111.32 * np.cos(np.radians(lat)), np.gradient(lat)[0] * 111.32
    celda = np.abs(dx_km * dy_km)
    area_eta = float(np.sum(celda[(np.abs(eta0) >= 0.1) & (z < 0)]))

    # Bloque A · la costa
    uz_loc = float(F.desplazamiento(np.array([[lon0]]), np.array([[lat0]]), nu)[2][0, 0])
    clon, clat, cz = datos.leer_batimetria(os.path.join(D["carpeta"], meta["batimetria_costa"][localidad]))
    cuz = F.desplazamiento(clon, clat, nu)[2]
    klon, klat, kuz = esc.uz_en_costa(clon, clat, cz, cuz)
    ee, nn = geo_a_km(lon, lat, lon0, lat0)
    cero = np.abs(uz) < 0.02 * np.abs(uz).max()
    d_bisagra = float(np.hypot(ee, nn)[cero].min()) if cero.any() else float("nan")
    niveles = np.round(np.arange(0, 3.01, 0.1), 2)
    if pleamar is not None:
        niveles = np.unique(np.append(niveles, float(pleamar)))
    a_antes, a_desp = esc.area_bajo_nivel(clon, clat, cz, cuz, niveles)
    nivel_ref = float(pleamar) if pleamar is not None else 1.0
    i_ref = int(np.argmin(np.abs(niveles - nivel_ref)))

    # Bloque B · perfil, tiempo de viaje y onda 1D
    if destino is None:
        dlon, dlat, tierra = esc.elegir_destino(lon, lat, eta0, blon, blat, bz, lon0, lat0)
    else:
        (dlon, dlat), tierra = destino, 0
    s, plon, plat, d_fuente = esc.perfil_hacia(lon0, lat0, dlon, dlat, mas_alla_km=150, tierra_km=30)
    zp = interpolar_malla(blon, blat, bz, plon, plat)
    ep = np.nan_to_num(interpolar_malla(lon, lat, eta0, plon, plat))
    up = np.nan_to_num(interpolar_malla(lon, lat, uz, plon, plat))
    s_costa, i_costa = esc.posicion_costa(s, zp)
    sm, hm = s[:i_costa + 1], -zp[:i_costa + 1]
    em = np.where(hm > 0, ep[:i_costa + 1], 0.0)
    lob = esc.lobulo_principal(sm, em)
    h_lob = float(np.mean(np.maximum(hm[lob["i0"]:lob["i1"] + 1], 1.0)))
    lam = 2 * lob["ancho_km"]
    i50 = int(np.where(hm >= 50)[0].max())
    s50 = float(sm[i50])
    t_borde = esc.tiempo_de_viaje(sm, hm, lob["s_fin"], s50) if lob["s_fin"] < s50 else 0.0
    t_pico = esc.tiempo_de_viaje(sm, hm, lob["s_extremo"], s50) if lob["s_extremo"] < s50 else 0.0
    ip = np.where((sm >= lob["s_extremo"]) & (hm < 200))[0]
    s_plat = float(sm[ip.min()]) if len(ip) else s50
    t_plat = esc.tiempo_de_viaje(sm, hm, s_plat, s50) if s_plat < s50 else 0.0
    t_acum = np.full_like(sm, np.nan)
    k = sm >= lob["s_extremo"]
    t_acum[k] = [esc.tiempo_de_viaje(sm, hm, lob["s_extremo"], x) for x in sm[k]]
    t_final = float(min(3 * 3600, max(t_pico, t_borde) + 3600))
    mod = esc.onda_larga_1d(sm, hm, em, t_final, registros_km=[s50], instantes_s=INSTANTES)
    uz50 = float(up[i50])
    serie = mod["series"][0] - uz50
    t_arr, pol, _, _ = esc.primer_arribo(mod["t"], serie - serie[0])
    subida = float(serie.max())
    t_subida = float(mod["t"][np.argmax(serie)])
    retiro = float(serie.min())
    t_retiro = float(mod["t"][np.argmin(serie)])

    r = dict(
        evento=evento, localidad=localidad, etiqueta=f"{evento} · {localidad}", fuente=fuente,
        tipo=EVENTOS[evento]["tipo"], fecha=EVENTOS[evento]["fecha"], id_usgs=meta["id_usgs"],
        lat=lat0, lon=lon0, Mw=float(F.mw()), n_sub=len(F), slip_max=float(F.resumen()["slip_max_m"]),
        eta_max=float(eta0.max()), eta_min=float(eta0.min()), area_eta_km2=area_eta,
        uz_loc=uz_loc, dnrm=-uz_loc, uz_costa_min=float(kuz.min()), uz_costa_max=float(kuz.max()),
        frac_baja=float(np.mean(kuz < 0)), d_bisagra=d_bisagra,
        pleamar=pleamar, fuente_marea=fuente_marea, nivel_ref=nivel_ref,
        area_ref_antes=float(a_antes[i_ref]), area_ref_desp=float(a_desp[i_ref]),
        d_fuente=float(d_fuente), tierra_en_perfil=int(tierra), s_costa=s_costa,
        lobulo=lob["signo"], eta_lob=lob["eta_extremo"], ancho_lob=lob["ancho_km"], lam=lam, h_lob=h_lob,
        razon=lam * 1e3 / h_lob, c_lob=float(np.sqrt(esc.G * h_lob)), d_costa_50=float(s_costa - s50),
        t_borde=t_borde, t_pico=t_pico, dentro=t_borde == 0.0, t_plat=t_plat, d_plat=float(s50 - s_plat),
        t_arr=t_arr, polaridad=pol, mar_primero={"baja": "se retira", "sube": "sube"}.get(pol, pol),
        subida=subida, t_subida=t_subida, retiro=retiro, t_retiro=t_retiro, uz50=uz50,
        amplif=subida / abs(lob["eta_extremo"]) if lob["eta_extremo"] != 0 else float("nan"),
        # arreglos para las figuras
        _lon=lon, _lat=lat, _z=z, _uz=uz, _eta0=eta0, _F=F,
        _clon=clon, _clat=clat, _cz=cz, _cuz=cuz, _kuz=kuz,
        _niveles=niveles, _a_antes=a_antes, _a_desp=a_desp,
        _s=s, _plon=plon, _plat=plat, _zp=zp, _ep=ep, _up=up, _sm=sm, _hm=hm, _em=em, _lob=lob,
        _s50=s50, _i50=i50, _t_acum=t_acum, _mod=mod, _serie=serie,
    )
    return r


def tabla(A, B):
    """Tabla de cifras de los dos escenarios."""
    import pandas as pd
    filas = [
        ("Tipo de sismo", "tipo", "{}"), ("Mw de la fuente", "Mw", "{:.2f}"),
        ("Deslizamiento máximo (m)", "slip_max", "{:.1f}"),
        ("η0 máximo / mínimo (m)", None, None), ("Área con |η0| ≥ 0,1 m (km²)", "area_eta_km2", "{:,.0f}"),
        ("uz en la localidad (m)", "uz_loc", "{:+.2f}"), ("Cambio del nivel relativo del mar (m)", "dnrm", "{:+.2f}"),
        ("Costa del recuadro que baja (%)", "frac_baja", "{:.0%}"), ("Distancia a la bisagra uz = 0 (km)", "d_bisagra", "{:.0f}"),
        ("Distancia localidad–fuente (km)", "d_fuente", "{:.0f}"), ("Lóbulo principal frente a la localidad", "lobulo", "{}"),
        ("λ ≈ 2 × ancho del lóbulo (km)", "lam", "{:.0f}"), ("h bajo el lóbulo (m)", "h_lob", "{:.0f}"),
        ("λ/h", "razon", "{:.0f}"), ("Celeridad bajo el lóbulo (km/h)", None, None),
        ("Tiempo de viaje desde el extremo (min)", "t_pico", None),
        ("En la costa, el mar primero", "mar_primero", "{}"),
        ("Mayor subida respecto del terreno (m)", "subida", "{:+.2f}"), ("Minuto de la mayor subida", "t_subida", None),
        ("Mayor retiro (m)", "retiro", "{:+.2f}"),
    ]
    out = {}
    for nombre, clave, f in filas:
        fila = []
        for R in (A, B):
            if nombre.startswith("η0 máximo"):
                v = f"{R['eta_max']:+.2f} / {R['eta_min']:+.2f}"
            elif nombre.startswith("Celeridad"):
                v = f"{R['c_lob'] * 3.6:.0f}"
            elif clave == "t_subida" and R["subida"] <= 0.05:
                v = "— (no sube)"
            elif clave in ("t_pico", "t_subida"):
                v = f"{R[clave] / 60:.1f}"
            else:
                v = f.format(R[clave])
            fila.append(v)
        out[nombre] = fila
    return pd.DataFrame.from_dict(out, orient="index", columns=[A["etiqueta"], B["etiqueta"]])


# ---------------------------------------------------------------------------
# Figuras
# ---------------------------------------------------------------------------
def _titulo(ax, R, i, texto):
    ax.set_title(f"{'AB'[i]} · {R['etiqueta']}\n{texto}", color=COLOR[i], fontsize=9.5)


def fig_fuente(A, B):
    fig, axs = plt.subplots(2, 2, figsize=(13, 10.5))
    vm = max(np.abs(A["_eta0"]).max(), np.abs(B["_eta0"]).max())
    ancho = max(max(R["_lon"].max() - R["_lon"].min(), R["_lat"].max() - R["_lat"].min()) for R in (A, B))
    for i, R in enumerate((A, B)):
        mar = np.where(R["_z"] < 0, R["_eta0"], np.nan)
        for fila, (v, txt) in enumerate(((vm, "misma escala de color y de distancia: TAMAÑO"),
                                         (None, "escala propia: FORMA y SIGNO"))):
            ax = axs[fila, i]
            gr.mapa_campo(ax, R["_lon"], R["_lat"], mar, R["_z"], "", v, barra=True)
            gr.contorno_falla(ax, R["_F"], color="0.5")
            gr.marcar(ax, R["lon"], R["lat"], R["localidad"], "o", "crimson", 7)
            if fila == 0:
                cx, cy = R["_lon"].mean(), R["_lat"].mean()
                ax.set_xlim(cx - ancho / 2 / np.cos(np.radians(cy)), cx + ancho / 2 / np.cos(np.radians(cy)))
                ax.set_ylim(cy - ancho / 2, cy + ancho / 2)
            _titulo(ax, R, i, f"η0 · Mw {R['Mw']:.2f} · {R['tipo']} · {txt}")
    plt.tight_layout()
    return fig


def fig_nivel(A, B):
    fig, ax = plt.subplots(figsize=(8, 3.6))
    x = np.arange(2); w = 0.36
    for i, R in enumerate((A, B)):
        v = [R["uz_loc"], R["dnrm"]]
        b = ax.bar(x + (i - 0.5) * w, v, w, color=COLOR[i], label=R["etiqueta"])
        for xi, vi in zip(x + (i - 0.5) * w, v):
            ax.text(xi, vi, f"{vi:+.2f}", ha="center", va="bottom" if vi >= 0 else "top", fontsize=8)
    ax.set_xticks(x, ["terreno de la localidad (uz)", "nivel relativo del mar (ΔNRM = −uz)"])
    ax.axhline(0, color="k", lw=0.8); ax.set_ylabel("m"); ax.legend(fontsize=8)
    ax.set_title("Cambio permanente en cada localidad")
    plt.tight_layout()
    return fig


def fig_costa(A, B):
    fig, axs = plt.subplots(1, 2, figsize=(13, 5.4))
    vm = max(np.abs(A["_cuz"]).max(), np.abs(B["_cuz"]).max(), 1e-3)
    for i, (R, ax) in enumerate(zip((A, B), axs)):
        gr.mapa_campo(ax, R["_clon"], R["_clat"], R["_cuz"], None, "", vm, barra=(i == 1))
        ax.contour(R["_clon"], R["_clat"], R["_cz"] + R["_cuz"], levels=[0], colors="#E07B00", linewidths=2.4)
        ax.contour(R["_clon"], R["_clat"], R["_cz"], levels=[0], colors="k", linewidths=0.9)
        gr.marcar(ax, R["lon"], R["lat"], R["localidad"], "o", "crimson", 7)
        _titulo(ax, R, i, f"uz en la costa: de {R['uz_costa_min']:+.2f} a {R['uz_costa_max']:+.2f} m · "
                          f"baja el {R['frac_baja']:.0%} de la costa")
    fig.suptitle("uz a 15″ (misma escala) · negro: costa antes · naranja: costa después · punteado: uz = 0", fontsize=10)
    plt.tight_layout()
    return fig


def fig_marea(A, B):
    fig, ax = plt.subplots(figsize=(8, 4))
    for i, R in enumerate((A, B)):
        ax.plot(R["_niveles"], R["_a_antes"], color=COLOR[i], lw=1.2, ls="--")
        ax.plot(R["_niveles"], R["_a_desp"], color=COLOR[i], lw=2.2, label=f"{R['etiqueta']} (punteado: antes)")
        if R["pleamar"] is not None:
            ax.axvline(R["pleamar"], color=COLOR[i], lw=0.8, ls=":")
    ax.set_xlabel("nivel del mar sobre el nivel medio (m)"); ax.set_ylabel("terreno bajo ese nivel (km²)")
    ax.set_title("Terreno emergido que queda bajo cada nivel del mar (recuadro de ±0,3°)")
    ax.legend(fontsize=8); ax.grid(alpha=0.3)
    plt.tight_layout()
    return fig


def fig_perfil(A, B):
    fig, axs = plt.subplots(2, 2, figsize=(14, 6.2), sharex="col", gridspec_kw=dict(height_ratios=[1.2, 1]))
    for i, R in enumerate((A, B)):
        a, b = axs[0, i], axs[1, i]
        lob = R["_lob"]
        a.plot(R["_s"], R["_ep"], color=COLOR[i], lw=2, label="η0")
        a.plot(R["_s"], R["_up"], color="0.4", lw=1, ls="--", label="uz")
        a.axvspan(lob["s_ini"], lob["s_fin"], color="#F2C14E", alpha=0.3, label="lóbulo principal")
        a.axhline(0, color="0.5", lw=0.7); a.axvline(0, color="crimson", lw=1); a.legend(fontsize=7)
        a.set_ylabel("m")
        _titulo(a, R, i, f"λ ≈ {R['lam']:.0f} km · h ≈ {R['h_lob']:.0f} m · λ/h ≈ {R['razon']:.0f}")
        zp = R["_zp"]
        b.fill_between(R["_s"], zp, zp.min() - 300, color="#E4DAC4")
        b.fill_between(R["_s"], zp, 0, where=zp < 0, color="#BFD9E6")
        b.plot(R["_s"], zp, "k", lw=0.8); b.axvline(R["_s50"], color="#1C6E7D", ls=":")
        b.set_xlabel("distancia a la localidad (km; negativo hacia la fuente)"); b.set_ylabel("elevación (m)")
    plt.tight_layout()
    return fig


def fig_viaje(A, B):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 3.9))
    for i, R in enumerate((A, B)):
        d = R["_s50"] - R["_sm"]                          # distancia hasta la isóbata de 50 m
        c = np.sqrt(esc.G * np.maximum(R["_hm"], 10.0)) * 3.6
        a1.plot(d, c, color=COLOR[i], label=R["etiqueta"])
        ta = R["_t_acum"]; j = R["_i50"]
        resto = np.where(np.arange(len(ta)) <= j, ta[j] - ta, np.nan) if np.isfinite(ta[j]) else ta * np.nan
        a2.plot(d, resto / 60, color=COLOR[i], lw=2, label=f"{R['etiqueta']}: {R['t_pico'] / 60:.0f} min")
    for a in (a1, a2):
        a.invert_xaxis(); a.grid(alpha=0.3); a.legend(fontsize=8)
        a.set_xlabel("distancia a la isóbata de 50 m frente a la costa (km)")
    a1.set_ylabel("c = √(g h) (km/h)"); a1.set_title("Celeridad de onda larga a lo largo de cada perfil")
    a2.set_ylabel("minutos hasta la costa"); a2.set_title("Tiempo de viaje desde el extremo del lóbulo")
    plt.tight_layout()
    return fig


def fig_onda(A, B):
    fig, axs = plt.subplots(len(INSTANTES), 2, figsize=(14, 1.5 * len(INSTANTES)), sharex="col")
    for i, R in enumerate((A, B)):
        m = R["_mod"]
        ylim = 1.15 * max(abs(R["_em"]).max(), 1e-3)
        for k, ti in enumerate(INSTANTES):
            a = axs[k, i]
            a.plot(R["_sm"], m["fotos"][float(ti)], color=COLOR[i], lw=1.5)
            if ti > 0:
                a.plot(R["_sm"], R["_em"] / 2, color="0.6", lw=0.8, ls="--")
            a.axhline(0, color="0.5", lw=0.6); a.axvline(R["_s50"], color="#1C6E7D", ls=":")
            a.set_ylim(-ylim, ylim)
            a.text(0.01, 0.78, f"t = {ti / 60:.0f} min", transform=a.transAxes, fontsize=8)
        axs[0, i].set_title(f"{'AB'[i]} · {R['etiqueta']} (gris: η0/2 · costa a la derecha)", color=COLOR[i], fontsize=9.5)
        axs[-1, i].set_xlabel("distancia (km)")
    plt.tight_layout()
    fig2, ax = plt.subplots(figsize=(12, 3.8))
    for i, R in enumerate((A, B)):
        ax.plot(R["_mod"]["t"] / 60, R["_serie"], color=COLOR[i], lw=1.6, label=R["etiqueta"])
        ax.axhline(-R["uz50"], color=COLOR[i], lw=0.8, ls="-.")
    ax.axhline(0, color="0.4", lw=0.8)
    ax.set_xlabel("minutos desde el sismo"); ax.set_ylabel("η − uz (m)")
    ax.set_title("Mareógrafos virtuales (isóbata de 50 m) en el mismo eje · raya y punto: nivel final esperado (−uz)")
    ax.legend(fontsize=8); ax.grid(alpha=0.3); plt.tight_layout()
    return fig, fig2


def fig_ficha(A, B):
    fig = plt.figure(figsize=(15, 10))
    fig.suptitle(f"Dos escenarios de deformación · A: {A['etiqueta']}  ·  B: {B['etiqueta']}", fontsize=13, weight="bold")
    vm = max(np.abs(A["_cuz"]).max(), np.abs(B["_cuz"]).max(), 1e-3)
    for i, R in enumerate((A, B)):
        ax = fig.add_subplot(2, 3, 1 + i)
        gr.mapa_campo(ax, R["_clon"], R["_clat"], R["_cuz"], None, "", vm, barra=False)
        ax.contour(R["_clon"], R["_clat"], R["_cz"] + R["_cuz"], levels=[0], colors="#E07B00", linewidths=2)
        ax.contour(R["_clon"], R["_clat"], R["_cz"], levels=[0], colors="k", linewidths=0.8)
        gr.marcar(ax, R["lon"], R["lat"], R["localidad"], "o", "crimson", 6)
        _titulo(ax, R, i, f"ΔNRM = {R['dnrm']:+.2f} m")
    ax = fig.add_subplot(2, 3, 3)
    for i, R in enumerate((A, B)):
        ax.plot(R["_niveles"], R["_a_desp"] - R["_a_antes"], color=COLOR[i], lw=2, label=R["etiqueta"])
    ax.axhline(0, color="0.4", lw=0.8); ax.set_xlabel("nivel del mar (m)"); ax.set_ylabel("km² que cambian")
    ax.set_title("Terreno bajo el nivel: después − antes"); ax.legend(fontsize=7); ax.grid(alpha=0.3)
    ax = fig.add_subplot(2, 3, 4)
    for i, R in enumerate((A, B)):
        ax.plot(R["_s"] - R["s_costa"], R["_ep"], color=COLOR[i], lw=2, label=f"λ/h ≈ {R['razon']:.0f}")
    ax.axhline(0, color="0.4", lw=0.8); ax.set_xlabel("distancia a la costa (km)"); ax.set_ylabel("η0 (m)")
    ax.set_title("η0 en los perfiles"); ax.legend(fontsize=8)
    ax = fig.add_subplot(2, 3, (5, 6))
    for i, R in enumerate((A, B)):
        ax.plot(R["_mod"]["t"] / 60, R["_serie"], color=COLOR[i], lw=1.6,
                label=f"{R['etiqueta']} · el mar primero {R['mar_primero']}")
    ax.axhline(0, color="0.4", lw=0.8); ax.set_xlabel("minutos"); ax.set_ylabel("η − uz (m)"); ax.grid(alpha=0.3)
    ax.set_title("Mareógrafos virtuales"); ax.legend(fontsize=8)
    plt.tight_layout(rect=(0, 0, 1, 0.95))
    return fig


# ---------------------------------------------------------------------------
# Lecturas: pistas de cada paso
# ---------------------------------------------------------------------------
def _n(R, i):
    return f"**{'AB'[i]} ({R['localidad']})**"


def _razon(a, b):
    a, b = abs(a), abs(b)
    if min(a, b) < 1e-9:
        return float("inf")
    return max(a, b) / min(a, b)


def _patron(tipo):
    t = tipo.lower()
    if "rumbo" in t:
        return ("el bloque se desplaza sobre todo en horizontal; η0 aparece como lóbulos estrechos de signo alterno, y buena "
                "parte viene del arrastre horizontal del agua sobre el relieve del fondo (Tanioka y Satake)")
    if "normal" in t:
        return "la corteza se estira y el bloque superior baja: domina la depresión, el orden inverso al de un sismo de interplaca"
    if "tsunami" in t:
        return ("un sismo inverso muy somero cerca de la fosa: deslizamiento grande en material blando, η0 concentrado "
                "junto a la fosa y mayor de lo que haría esperar su magnitud")
    return "un dipolo: levantamiento del lado de la fosa y hundimiento del lado de tierra"


def lectura_fuente(A, B):
    may, men = (A, B) if A["Mw"] >= B["Mw"] else (B, A)
    dM = may["Mw"] - men["Mw"]
    t = [f"- **Tamaño.** {may['evento']} (Mw {may['Mw']:.2f}) frente a {men['evento']} (Mw {men['Mw']:.2f}): "
         f"una diferencia de {dM:.2f} unidades equivale a unas **{10 ** (1.5 * dM):.0f} veces más momento sísmico**. "
         f"El η0 máximo pasa de {men['eta_max']:.2f} a {may['eta_max']:.2f} m (×{_razon(may['eta_max'], men['eta_max']):.1f}) "
         f"y el área con |η0| ≥ 0,1 m, de {men['area_eta_km2']:,.0f} a {may['area_eta_km2']:,.0f} km². "
         + ("La magnitud agranda más el **área** deformada que la altura: la altura depende sobre todo del deslizamiento y de su profundidad."
            if _razon(may['area_eta_km2'], men['area_eta_km2']) > _razon(may['eta_max'], men['eta_max'])
            else "Aquí la altura crece más que el área: el deslizamiento del evento mayor es más somero o más concentrado, cerca de la fosa.")]
    if A["tipo"] != B["tipo"]:
        t.append(f"- **Mecanismo.** A es «{A['tipo']}» y B es «{B['tipo']}». El mecanismo decide el **patrón de signos**: "
                 f"en A, {_patron(A['tipo'])}; en B, {_patron(B['tipo'])}. Comparen esto con la fila inferior de mapas.")
    else:
        t.append(f"- **Mecanismo.** Los dos son «{A['tipo']}», así que el patrón de signos es parecido: "
                 "las diferencias vienen del tamaño, de la profundidad del deslizamiento y de la posición de la localidad.")
    t.append(f"- **Signo.** η0 mínimo: A {A['eta_min']:+.2f} m, B {B['eta_min']:+.2f} m. "
             "Una depresión grande frente a la costa anuncia que el mar puede retirarse antes de subir (se verá en el Paso 7).")
    return "\n".join(t)


def lectura_nivel(A, B):
    t = []
    for i, R in enumerate((A, B)):
        sent = "sube" if R["uz_loc"] > 0 else "baja"
        efecto = ("el mar queda **más alto** respecto del terreno: la pleamar llega más lejos"
                  if R["dnrm"] > 0 else "el mar queda **más bajo** respecto del terreno: playas y fondos someros emergen")
        t.append(f"- {_n(R, i)}: la localidad **{sent} {abs(R['uz_loc']):.2f} m**; {efecto}.")
    if np.sign(A["uz_loc"]) != np.sign(B["uz_loc"]):
        t.append("- **Diferencia clave:** una localidad sube y la otra baja. No depende del tamaño del sismo, sino de "
                 "**dónde está la localidad respecto de la bisagra** (uz = 0): sobre el bloque que se levanta o sobre el que se hunde.")
    else:
        t.append(f"- **Semejanza:** las dos localidades {'suben' if A['uz_loc'] > 0 else 'bajan'}; "
                 f"el cambio es {_razon(A['uz_loc'], B['uz_loc']):.1f} veces mayor en "
                 f"{(A if abs(A['uz_loc']) > abs(B['uz_loc']) else B)['localidad']}.")
    t.append("- **Para recordar:** este cambio no se va con el tsunami. Es el nivel de referencia sobre el que llegará la ola "
             "y sobre el que vivirá la localidad después.")
    return "\n".join(t)


def lectura_costa(A, B):
    t = []
    for i, R in enumerate((A, B)):
        t.append(f"- {_n(R, i)}: baja el {R['frac_baja']:.0%} de la costa del recuadro; uz va de {R['uz_costa_min']:+.2f} "
                 f"a {R['uz_costa_max']:+.2f} m; la bisagra (uz = 0) está a {R['d_bisagra']:.0f} km de la localidad.")
    cerca = A if A["d_bisagra"] < B["d_bisagra"] else B
    t.append(f"- **Pista:** {cerca['localidad']} está más cerca de la bisagra ({cerca['d_bisagra']:.0f} km). Cerca de la bisagra, "
             "pequeños cambios en la fuente (profundidad, buzamiento, rigidez) pueden cambiar el signo de uz: el escenario es **más incierto**.")
    t.append("- **Línea de costa:** donde la línea naranja se separa de la negra, la playa es tan plana que unos decímetros de "
             "hundimiento o de levantamiento mueven la orilla cientos de metros. A 450 m de resolución solo se ven los casos extremos.")
    return "\n".join(t)


def lectura_marea(A, B):
    t = []
    for i, R in enumerate((A, B)):
        ref = (f"la pleamar de {R['pleamar']} m ({R['fuente_marea']})" if R["pleamar"] is not None
               else "un nivel de 1 m (falta la pleamar oficial)")
        d = R["area_ref_desp"] - R["area_ref_antes"]
        t.append(f"- {_n(R, i)}: con {ref}, el terreno bajo el nivel del mar pasa de {R['area_ref_antes']:.1f} a "
                 f"{R['area_ref_desp']:.1f} km² ({d:+.1f} km²).")
    t.append("- **Pista:** el mismo hundimiento pesa más donde la costa es baja y plana (la curva sube rápido) y donde la "
             "marea es grande. Una costa alta y acantilada casi no cambia aunque se hunda. Esto es exposición del terreno, "
             "no inundación por tsunami: esa se modela en la Unidad 4.")
    return "\n".join(t)


def lectura_perfil(A, B):
    t = []
    for i, R in enumerate((A, B)):
        t.append(f"- {_n(R, i)}: lóbulo principal de **{R['lobulo']}** ({R['eta_lob']:+.2f} m), λ ≈ {R['lam']:.0f} km sobre "
                 f"h ≈ {R['h_lob']:.0f} m → **λ/h ≈ {R['razon']:.0f}**; c ≈ {R['c_lob'] * 3.6:.0f} km/h.")
    for i, R in enumerate((A, B)):
        if R["razon"] < 20:
            t.append(f"- ⚠️ En {R['localidad']}, λ/h < 20: la onda inicial es estrecha para la profundidad. La aproximación de "
                     "aguas someras está en su límite y la **dispersión** puede importar (tema de la Unidad 3).")
    rap = A if A["c_lob"] > B["c_lob"] else B
    t.append(f"- **Pista:** la velocidad no depende de la altura de la ola ni de la magnitud, solo de la profundidad. "
             f"La onda de {rap['localidad']} viaja más rápido porque nace sobre agua más profunda ({rap['h_lob']:.0f} m).")
    t.append("- **Enlace con la Unidad 3:** cuando λ/h ≫ 20, se justifican las ecuaciones de aguas someras, c = √(g h), "
             "y explica por qué el tsunami «siente» el fondo aunque el océano tenga kilómetros de profundidad.")
    return "\n".join(t)


def lectura_viaje(A, B):
    t = []
    for i, R in enumerate((A, B)):
        if R["dentro"]:
            t.append(f"- {_n(R, i)}: el lóbulo principal llega hasta la costa. La localidad está **dentro de la zona deformada**: "
                     f"el agua frente a ella se mueve desde el primer segundo y el extremo del lóbulo está a {R['t_pico'] / 60:.0f} min.")
        else:
            t.append(f"- {_n(R, i)}: la onda principal empieza a llegar a los **{R['t_borde'] / 60:.0f} min** y su extremo "
                     f"a los **{R['t_pico'] / 60:.0f} min**; la fuente está a {R['d_fuente']:.0f} km.")
    for i, R in enumerate((A, B)):
        if R["t_pico"] > 0 and R["t_plat"] > 0:
            t.append(f"- {_n(R, i)}: de sus {R['t_pico'] / 60:.0f} min, **{R['t_plat'] / 60:.0f} min ({R['t_plat'] / R['t_pico']:.0%})** "
                     f"se gastan en los últimos {R['d_plat']:.0f} km, sobre la plataforma (h < 200 m).")
    lento = A if A["t_pico"] > B["t_pico"] else B
    t.append(f"- **Pista:** {lento['localidad']} tiene más tiempo. El tiempo no es proporcional a la distancia: en aguas "
             "profundas la onda cruza cientos de km en pocos minutos y sobre la plataforma avanza a decenas de km/h. "
             "Una plataforma ancha da minutos; una fuente bajo la plataforma, como cuando la localidad está dentro de la zona deformada, no da ninguno.")
    t.append("- **Para la gestión (no se modela aquí):** el tiempo disponible define si la alerta es por sensación del sismo "
             "(evacuación inmediata) o si hay margen para una alerta institucional.")
    return "\n".join(t)


def lectura_onda(A, B):
    t = ["- **Reparto:** en las fotos, η0 se divide en dos frentes de la mitad de altura (línea gris): uno va a la costa y "
         "otro mar adentro. Lo que llega no es η0."]
    for i, R in enumerate((A, B)):
        sub = (f"la mayor subida es de **{R['subida']:+.2f} m** a los {R['t_subida'] / 60:.0f} min "
               f"(×{R['amplif']:.1f} respecto del extremo del lóbulo)" if R["subida"] > 0.05
               else "el mar **no supera su nivel previo** respecto del terreno: la costa se levantó tanto como la ola")
        t.append(f"- {_n(R, i)}: el mar primero **{R['mar_primero']}**; {sub}; mayor retiro {R['retiro']:+.2f} m.")
    if A["mar_primero"] != B["mar_primero"]:
        t.append("- **Diferencia clave:** en una localidad el mar se retira primero y en la otra sube. La primera señal depende "
                 "de qué parte de η0 está más cerca de la costa (el lóbulo positivo o el negativo) y de si la propia costa se "
                 "movió con el fondo. Un retiro del mar es una alerta natural, pero su ausencia no significa que no venga la ola.")
    else:
        t.append(f"- **Semejanza:** en las dos localidades el mar primero {A['mar_primero']}.")
    t.append("- **Asomeramiento:** al entrar en la plataforma la onda se frena, se acorta y crece (ley de Green, η ∝ h^(−1/4)). "
             "Por eso la subida frente a la costa puede superar a η0. El modelo 1D exagera esa subida porque no reparte la "
             "energía en 2D y porque la costa es una pared que refleja: las cifras son orientativas.")
    return "\n".join(t)


def lectura_guiada(A, B, prediccion=None):
    """Texto final en Markdown: conceptos, semejanzas, diferencias y enlace con la Unidad 3."""
    def f(R):
        return R["localidad"]
    sem, dif = [], []
    if A["tipo"] == B["tipo"]:
        sem.append(f"Mecanismo: ambos son «{A['tipo']}».")
    else:
        dif.append(f"Mecanismo: A «{A['tipo']}» frente a B «{B['tipo']}».")
    (sem if np.sign(A["uz_loc"]) == np.sign(B["uz_loc"]) else dif).append(
        f"Movimiento de la localidad: {f(A)} {'sube' if A['uz_loc'] > 0 else 'baja'} ({A['uz_loc']:+.2f} m) y "
        f"{f(B)} {'sube' if B['uz_loc'] > 0 else 'baja'} ({B['uz_loc']:+.2f} m).")
    (sem if A["mar_primero"] == B["mar_primero"] else dif).append(
        f"Primera señal en la costa: en {f(A)} el mar {A['mar_primero']}; en {f(B)}, {B['mar_primero']}.")
    (sem if A["dentro"] == B["dentro"] else dif).append(
        f"Posición respecto de la zona deformada: {f(A)} {'dentro' if A['dentro'] else 'fuera'}, "
        f"{f(B)} {'dentro' if B['dentro'] else 'fuera'}.")
    (sem if (A["razon"] > 20) == (B["razon"] > 20) else dif).append(
        f"Régimen de onda larga: λ/h ≈ {A['razon']:.0f} en {f(A)} y ≈ {B['razon']:.0f} en {f(B)}.")
    dif.append(f"Tamaño: Mw {A['Mw']:.2f} frente a {B['Mw']:.2f}; η0 máximo {A['eta_max']:.2f} frente a {B['eta_max']:.2f} m.")
    dif.append(f"Tiempo hasta el extremo del lóbulo: {A['t_pico'] / 60:.0f} min en {f(A)} y {B['t_pico'] / 60:.0f} min en {f(B)}.")

    L = [f"# Lectura guiada · {A['etiqueta']} frente a {B['etiqueta']}", "",
         "## 1. De la fuente a la deformación",
         lectura_fuente(A, B), "",
         "**Concepto:** la deformación cosísmica (Okada) depende del tamaño de la ruptura, del deslizamiento y de su "
         "profundidad, y del mecanismo. η0 es esa deformación vista desde la superficie del mar (Tanioka y Satake, Kajiura).", "",
         "## 2. La costa después del sismo",
         lectura_nivel(A, B), lectura_costa(A, B), lectura_marea(A, B), "",
         "**Concepto:** el nivel relativo del mar cambia de forma permanente en −uz. El escenario de amenaza no es solo la ola: "
         "también es la nueva línea de base sobre la que llegan la ola, la marea y los oleajes de los años siguientes.", "",
         "## 3. La onda inicial vista desde la Unidad 3",
         lectura_perfil(A, B), lectura_viaje(A, B), lectura_onda(A, B), "",
         "**Concepto:** la superficie inicial del mar se comporta como una onda larga que se reparte, viaja a √(g h) y crece "
         "al llegar a menor profundidad.", "",
         "## 4. Semejanzas", *([f"- {x}" for x in sem] or ["- (ninguna de las comparadas)"]), "",
         "## 5. Diferencias", *[f"- {x}" for x in dif], "",
         "## 6. Lo que se llevan a la Unidad 3",
         "- ¿Por qué c = √(g h) no depende de la altura de la ola? ¿Hasta qué λ/h es válida esa aproximación?",
         "- ¿Cómo cambia la altura de la onda al pasar del talud a la plataforma (asomeramiento, ley de Green)?",
         "- ¿Qué parte de la energía se va mar adentro y qué parte llega a la costa? ¿Qué cambia en 2D (dispersión geométrica, refracción)?",
         "- ¿Por qué la primera señal puede ser un retiro del mar y qué la determina?",
         "- ¿Qué necesitarían para pasar de este perfil 1D a una inundación en el territorio (Unidad 4)?",
         ]
    if prediccion:
        L += ["", "## 7. Predicción frente a modelo"]
        for k, v in prediccion.items():
            L.append(f"- **{k}:** {v}")
    L += ["", "*Límites:* modelo lineal 1D sobre un perfil, sin dispersión en 2D, fricción ni inundación; "
          "batimetría ETOPO 2022; terreno bajo el nivel por criterio de «bañera». Las cifras sirven para comparar, no para planificar."]
    return "\n".join(L)


def exportar(A, B, carpeta, lectura_md, fig, comparacion=None):
    """Guarda la figura, la lectura guiada, la tabla y los datos de los dos escenarios."""
    os.makedirs(carpeta, exist_ok=True)
    base = f"comparacion_{slug(A['localidad'])}_vs_{slug(B['localidad'])}"
    fig.savefig(os.path.join(carpeta, base + ".png"), dpi=150)
    with open(os.path.join(carpeta, base + "_lectura.md"), "w", encoding="utf-8") as fh:
        fh.write(lectura_md)
    tabla(A, B).to_csv(os.path.join(carpeta, base + "_tabla.csv"))
    if comparacion is not None:
        comparacion.to_csv(os.path.join(carpeta, base + "_prediccion.csv"))
    limpio = lambda R: {k: (v if not isinstance(v, (np.floating, np.integer)) else v.item())
                        for k, v in R.items() if not k.startswith("_")}
    with open(os.path.join(carpeta, base + ".json"), "w", encoding="utf-8") as fh:
        json.dump(dict(A=limpio(A), B=limpio(B)), fh, ensure_ascii=False, indent=2, default=float)
    for i, R in enumerate((A, B)):
        import pandas as pd
        pd.DataFrame(dict(t_min=R["_mod"]["t"] / 60, eta_menos_uz_m=R["_serie"])).to_csv(
            os.path.join(carpeta, f"mareografo_{'AB'[i]}_{slug(R['localidad'])}.csv"), index=False)
    return sorted(os.listdir(carpeta))
