"""Pruebas del paquete deformacion. Ejecutar: python -m pytest -q tests/"""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import deformacion as dfm  # noqa: E402


def test_tabla2_okada1985_caso2():
    # Okada (1985), Tabla 2, caso 2: x=2, y=3, d=4, δ=70°, L=3, W=2 (4 cifras publicadas)
    ux, uy, uz = dfm.okada85(2.0, 3.0, 4.0, 70.0, 3.0, 2.0, U1=1.0)
    assert np.allclose([ux, uy, uz], [-8.689e-3, -4.298e-3, -2.747e-3], rtol=5e-4, atol=0)
    ux, uy, uz = dfm.okada85(2.0, 3.0, 4.0, 70.0, 3.0, 2.0, U2=1.0)
    assert np.allclose([ux, uy, uz], [-4.682e-3, -3.527e-2, -3.564e-2], rtol=5e-4, atol=0)


def test_linealidad_y_escala():
    x = np.linspace(-50, 150, 51); y = np.linspace(-80, 80, 41)
    X, Y = np.meshgrid(x, y)
    a = dfm.okada85(X, Y, 20, 15, 100, 50, U2=1.0)[2]
    b = dfm.okada85(X, Y, 20, 15, 100, 50, U2=2.0)[2]
    c = dfm.okada85(2 * X, 2 * Y, 40, 15, 200, 100, U2=1.0)[2]
    assert np.allclose(b, 2 * a) and np.allclose(c, a)


def test_inversa_levanta_sobre_el_borde_superior():
    f = dfm.falla_uniforme(-80, 0, 15, 0, 15, 90, L=100, W=50, slip=2.0)
    s = f.subfallas[0]
    # rumbo 0 → buza al este: el borde superior está al oeste del centroide
    lon_sup, _ = dfm.km_a_geo(-0.5 * s.W * np.cos(np.radians(15)), 0, -80, 0)
    uz_sup = f.desplazamiento(np.array([lon_sup]), np.array([0.0]))[2][0]
    assert uz_sup > 0.5


def test_convencion_rake_aki_richards():
    # λ = 0 (lateral izquierda): el bloque de techo se mueve en la dirección del rumbo.
    # Falla vertical-ish de rumbo 0 que buza al este: el techo está al este.
    f = dfm.falla_uniforme(-80, 0, 10, 0, 80, 0, L=60, W=20, slip=1.0)
    lon_e, _ = dfm.km_a_geo(15, 0, -80, 0)
    uE, uN, uz = f.desplazamiento(np.array([lon_e]), np.array([0.0]))
    assert uN[0] > 0


def test_subdividir_equivale_a_uniforme():
    f = dfm.falla_uniforme(-80, 0, 20, 30, 20, 90, L=80, W=40, slip=1.5)
    g = dfm.subdividir(f, 8, 4)
    LON, LAT = dfm.malla((-81.5, -78.5, -1.5, 1.5), 0.1)
    a = f.desplazamiento(LON, LAT)[2]
    b = g.desplazamiento(LON, LAT)[2]
    assert np.max(np.abs(a - b)) < 1e-4 * np.abs(a).max()
    assert abs(f.momento() - g.momento()) / f.momento() < 1e-9


def test_rotacion_coherente():
    LON, LAT = dfm.malla((-81.5, -78.5, -1.5, 1.5), 0.05)
    a = dfm.falla_uniforme(-80, 0, 20, 0, 20, 90, L=80, W=40, slip=1.0).desplazamiento(LON, LAT)[2]
    b = dfm.falla_uniforme(-80, 0, 20, 90, 20, 90, L=80, W=40, slip=1.0).desplazamiento(LON, LAT)[2]
    # Rumbo 90 = rumbo 0 rotado 90° en sentido horario: comparar máximos y simetría
    assert np.isclose(a.max(), b.max(), rtol=2e-2) and np.isclose(a.min(), b.min(), rtol=2e-2)


def test_kajiura():
    LON, LAT = dfm.malla((-82, -78, -2, 2), 1 / 60)
    z = -4000 * np.ones_like(LON)
    r2 = dfm.geo_a_km(LON, LAT, -80, 0)
    R2 = r2[0] ** 2 + r2[1] ** 2
    ancho = np.exp(-R2 / (2 * 80.0 ** 2))       # 80 km >> 4 km: casi sin cambio
    angosto = np.exp(-R2 / (2 * 3.0 ** 2))      # 3 km < 4 km: se atenúa mucho
    assert dfm.filtro_kajiura(ancho, z, LON, LAT).max() > 0.97
    assert dfm.filtro_kajiura(angosto, z, LON, LAT).max() < 0.5


def test_param_usgs_y_dtopo(tmp_path):
    p = tmp_path / "f.param"
    p.write_text(
        "#Total number of fault_segments=     1\n"
        "#Fault_segment =   1 nx(Along-strike)=   2 Dx= 20.00km ny(downdip)=   1 Dy= 20.00km\n"
        "#Boundary of Fault_segment     1. EQ in cell (1,1). Lon:  -80.0000   Lat:    0.0000\n"
        "#Lat. Lon. depth slip rake strike dip t_rup t_ris t_fal mo\n"
        "  0.0000  -80.0000  15.0  150.0  90.0  20.0  15.0  0.0  4.0  4.0  1.8e+27\n"
        "  0.1700  -79.9400  15.0  250.0  95.0  20.0  15.0  8.0  4.0  4.0  3.0e+27\n")
    f = dfm.leer_param_usgs(str(p))
    assert len(f) == 2 and np.isclose(f.slip.max(), 2.5) and f.subfallas[0].L == 20.0
    from deformacion.exportar import escribir_dtopo_tt3
    LON, LAT = dfm.malla((-80.5, -79.5, -0.5, 0.5), 0.1)
    dz = f.desplazamiento(LON, LAT)[2]
    escribir_dtopo_tt3(str(tmp_path / "d.tt3"), LON, LAT, dz)
    lineas = (tmp_path / "d.tt3").read_text().splitlines()
    assert int(lineas[0].split()[0]) == LON.shape[1] and len(lineas) == 9 + LON.shape[0]


def test_subfalla_que_asoma_se_recorta():
    # Centroide a 0,5 km con W = 10 km y δ = 15°: el borde superior quedaría sobre el fondo
    s = dfm.Subfalla(-80, 0, 0.5, 0, 15, 90, 10, 10, 1.0)
    assert s.prof_sup < 0
    LON, LAT = dfm.malla((-80.5, -79.5, -0.5, 0.5), 0.02)
    uz = s.desplazamiento(LON, LAT)[2]
    assert np.all(np.isfinite(uz)) and 0.1 < np.abs(uz).max() < 2.0


# ---------------------------------------------------------------------------
# Escenario de la localidad (práctica 2 de la Unidad 2)
# ---------------------------------------------------------------------------
from deformacion import escenario as esc  # noqa: E402


def test_tiempo_de_viaje_profundidad_constante():
    s = np.linspace(-200, 0, 401); h = np.full_like(s, 4000.0)
    t = esc.tiempo_de_viaje(s, h, -200, 0)
    assert abs(t - 200e3 / np.sqrt(9.81 * 4000)) < 1.0


def test_onda_1d_se_reparte_en_dos_mitades_y_viaja_a_c():
    s = np.arange(-1500.0, 0.5, 2.0); h = np.full_like(s, 4000.0)
    eta0 = np.exp(-((s + 750) / 30.0) ** 2)
    c = np.sqrt(9.81 * 4000)
    t_fin = 300e3 / c                                 # cada frente recorre 300 km
    r = esc.onda_larga_1d(s, h, eta0, t_fin, instantes_s=[t_fin])
    foto = list(r["fotos"].values())[0]
    der = foto[s > -750]; izq = foto[s < -750]
    assert abs(der.max() - 0.5) < 0.05 and abs(izq.max() - 0.5) < 0.05
    assert abs(s[s > -750][np.argmax(der)] - (-450)) < 10


def test_primer_arribo_detecta_retiro():
    t = np.linspace(0, 3600, 3601)
    serie = -0.5 * np.exp(-((t - 1200) / 120.0) ** 2) + 1.0 * np.exp(-((t - 1500) / 120.0) ** 2)
    ta, pol, mx, mn = esc.primer_arribo(t, serie)
    assert pol == "baja" and 800 < ta < 1200 and mx > 0.9 and mn < -0.4


def test_area_bajo_nivel_con_hundimiento():
    lon, lat = np.meshgrid(np.linspace(-80, -79.9, 11), np.linspace(0, 0.1, 11))
    z = np.tile(np.linspace(-2, 3, 11), (11, 1))
    antes, despues = esc.area_bajo_nivel(lon, lat, z, np.full_like(z, -1.0), [1.0])
    assert despues[0] > antes[0]


def test_perfil_hacia_y_costa():
    s, lon, lat, d = esc.perfil_hacia(-80.0, 0.0, -81.0, 0.0, mas_alla_km=50, tierra_km=10)
    assert abs(d - 111.3) < 1.5 and lon[0] < -81.0 and abs(s[np.argmin(np.abs(s))]) <= 0.5
    z = np.where(s < -5, -100.0, 10.0)
    sc, ic = esc.posicion_costa(s, z)
    assert sc < -5 and z[ic] < 0


def test_comparar_dos_escenarios():
    import os
    from deformacion import comparar as cmp
    raiz = os.path.join(os.path.dirname(__file__), "..", "datos", "eventos")
    A = cmp.calcular(raiz, "Pedernales 2016", "Pedernales")
    B = cmp.calcular(raiz, "Samoa 2009", "Apia")
    assert A["uz_loc"] > 0 and B["mar_primero"] == "se retira"
    assert B["t_pico"] > A["t_pico"]
    txt = cmp.lectura_guiada(A, B)
    assert "Semejanzas" in txt and "Diferencias" in txt and "Unidad 3" in txt
    assert cmp.tabla(A, B).shape[1] == 2


# ---------------------------------------------------------------------------
# Unidad 3 · propagación (prácticas 3.1 a 3.4)
# ---------------------------------------------------------------------------
def _oceano(h, paso=1 / 60, ancho=3.0):
    lon, lat = np.meshgrid(np.arange(-ancho, ancho + paso / 2, paso), np.arange(-ancho, ancho + paso / 2, paso))
    return lon, lat, h(lon, lat) * np.ones_like(lon)


def test_tiempo_minimo_con_fondo_plano():
    from deformacion import propagacion as p
    lon, lat, h = _oceano(lambda x, y: 4000.0, ancho=1.5)
    c = lon.shape[0] // 2
    T, _ = p.tiempos_minimos(lon, lat, h, c, c)
    d = np.hypot(*dfm.geo_a_km(lon, lat, 0, 0)) * 1e3
    m = d > 50e3
    razon = T[m] * np.sqrt(9.81 * 4000) / d[m]
    assert razon.min() > 0.99 and razon.max() < 1.025


def test_ruta_rapida_no_cruza_tierra():
    from deformacion import propagacion as p
    lon, lat, h = _oceano(lambda x, y: np.where((np.abs(x) < 0.02) & (y > -1.0), -10.0, 1000.0), ancho=1.5)
    f = lon.shape[0] // 2
    T, pred = p.tiempos_minimos(lon, lat, h, f, f - 30)
    k = p._camino(pred, f * lon.shape[1] + f + 30, f * lon.shape[1] + f - 30)
    assert (h.ravel()[k] > 0).all() and lat.ravel()[k].min() < -0.95


def test_rayos_cumplen_snell():
    # fondo que cambia solo con x: sen(θ)/c debe conservarse
    from deformacion import propagacion as p
    lon, lat, h = _oceano(lambda x, y: 2500 - 900 * x)
    R = p.trazar_rayos(lon, lat, h, (0.0, 0.0), (1.5, 0.9), ancho_km=0, suaviza_km=0.1, h_min=300)
    n = abs(R["fin"][0])
    x, _ = dfm.km_a_geo(R["X"][:n, 0], R["Y"][:n, 0], 0, 0)
    q = np.sin(R["TH"][:n, 0]) / np.sqrt(2500 - 900 * x)
    assert np.allclose(q, q[0], rtol=0.01)


def test_formulas_de_propagacion():
    from deformacion import propagacion as p
    assert np.isclose(p.celeridad_completa(500e3, 1000), p.celeridad(1000), rtol=1e-3)
    h = p.profundidad_limite(0.5, 4000, 1.2)
    assert np.isclose(p.green(0.5, 4000, h, 1.2) / h, 0.1)


def test_valores_de_la_practica3_completos():
    from deformacion import propagacion as p
    V = p.leer_valores(os.path.join(os.path.dirname(__file__), ".."))
    assert {(v["evento"], v["localidad"]) for v in V} == \
        {(e, l) for e in dfm.EVENTOS for l in dfm.LOCALIDADES[e]}
    for v in V:
        s = p.caso(V, v["evento"], v["localidad"])["sol"]
        assert np.isclose(v["perfil"]["s_km"][-1], v["datos"]["L_km"], atol=0.6)
        assert all(np.isfinite(s[k]) and s[k] >= 0 for k in p.MAGNITUDES)
    assert set(p.CONTRASTE) == set(dfm.EVENTOS)


def test_casos_de_apoyo_y_registro(tmp_path):
    from deformacion import propagacion as p
    V = p.leer_valores(os.path.join(os.path.dirname(__file__), ".."))
    for v in V:
        propio = (v["evento"], v["localidad"])
        for runup in (False, True):
            E, K = p.casos_de_apoyo(V, *propio, runup=runup)
            claves = {(c["evento"], c["localidad"]) for c in (E, K)}
            assert len(claves) == 2 and propio not in claves
        if runup:                                   # el caso por completar usa la otra ley
            assert E["sol"]["rompe"] != K["sol"]["rompe"]
        r = p.caso(V, *propio)
        for pasos in (p.pasos_arribo(r), p.pasos_altura(r), p.pasos_runup(r)):
            assert len(p.tabla_pasos(pasos).split("\n")) == len(pasos) + 2
            assert p.tabla_pasos(pasos, faltan=2).count("les toca") == 2
    t = p.verificar(r["sol"], Kr=r["sol"]["Kr"])
    ruta, reg = p.guardar_registro(str(tmp_path), "3.2", "Grupo 1", r, "ok", t, t)
    assert os.path.exists(ruta) and len(reg) == 2


def test_refuerzo_y_lineas():
    from deformacion import propagacion as p
    assert np.isclose(p.REFUERZO["x_h"][1], 4077, atol=2)
    assert (p.comprobar(**{k: v[1] for k, v in p.REFUERZO.items()})["Resultado"] == "✔ correcto").all()
    marcas = {k: "error" if v[0] else "bien" for k, v in p.LINEAS.items()}
    assert p.revisar_lineas(**marcas).count("✔") == 5
