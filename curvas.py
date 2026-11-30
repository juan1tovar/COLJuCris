import Seccion as s
from math import sin, cos, tan, radians, log, pi, isfinite
from numbers import Integral, Real
import numpy as np
import public_data as pd
from typing import NamedTuple


vcc = pd.column_design_factors
il = pd.iteration_limit


def _es_real_finito(valor):
    return (
        isinstance(valor, Real)
        and not isinstance(valor, bool)
        and isfinite(valor)
    )


def _validar_intervalo_curva(metodo, div, angi, angf):
    if not _es_real_finito(div) or div <= 0:
        raise ValueError('{}: div debe ser finito y mayor que cero'.format(metodo))
    if not _es_real_finito(angi) or not _es_real_finito(angf):
        raise ValueError('{}: los ángulos deben ser finitos'.format(metodo))


# calcula la deformación unitara en la varilla a tracción
# para que de un determinado valor de fi.
def calc_es_with_fi(fi, fy, Es):
    return (fy/Es+(fi-vcc['ficomp'])
            * (vcc['deftrac']-fy/Es)/(vcc['fitracc']-vcc['ficomp']))


def calc_d(seccion, angulo):
    xyConc = seccion.cord_conc(angulo)
    xyRef = seccion.cord_ref(angulo)
    return max(xyConc[:, 1])-min(xyRef[:, 1])


def buscar_punto_with_fi(seccion, fi, asol, angulo=None, c=None):
    if (
        not _es_real_finito(fi)
        or fi < vcc['ficomp']
        or fi > vcc['fitracc']
    ):
        raise ValueError(
            'fi debe ser finito y estar entre ficomp y fitracc (%.3f a %.3f)'
            % (vcc['ficomp'], vcc['fitracc'])
        )
    if not _es_real_finito(asol):
        raise ValueError('asol debe ser finito')
    if angulo is not None and not _es_real_finito(angulo):
        raise ValueError('angulo debe ser finito')
    # fy = 420
    # Es = 200000
    es = calc_es_with_fi(fi, 420, 200000)
    x = cos(radians(asol))
    y = sin(radians(asol))
    pos = ((y/x < -1) or (y/x > 1)) and (y < 0)

    if (angulo is None) and (c is None):
        asol = s.calc_ang(x, y, pos)
        c = calc_d(seccion, asol)/(1+es/vcc['defConc'])  # d*defConc/(defConc+defsteel)
        res = s.resultante(seccion, asol, c)
        es = calc_es_with_fi(fi, res.barra_extrema.fy, res.barra_extrema.Es)
        angulo = s.calc_ang(res.FxX, res.FxY, pos)  # Primera aproximación del ángulo
        c = calc_d(seccion, angulo)/(1+es/vcc['defConc'])  # d*defConc/(defConc+defsteel)
    elif angulo is None:
        asol = s.calc_ang(x, y, pos)
        res = s.resultante(seccion, asol, c)
        es = calc_es_with_fi(fi, res.barra_extrema.fy, res.barra_extrema.Es)
        angulo = s.calc_ang(res.FxX, res.FxY, pos)  # Primera aproximación del ángulo
    elif c is None:
        c = calc_d(seccion, angulo)/(1+es/vcc['defConc'])

    res = s.fi_result(seccion, angulo, c)
    errA = abs(asol-s.calc_ang(res.phi_FxX, res.phi_FxY, positive=pos))
    if errA < il['errA']:
        return s.PuntoResult(angulo, c)

    es = calc_es_with_fi(fi, res.barra_extrema.fy, res.barra_extrema.Es)
    deltaC = 1
    deltaA = 1
    ies = 0
    while (deltaC > il['errC']) or (deltaA > il['errA']):
        if ies >= il['ies']:
            raise RuntimeError(
                'buscar_punto_with_fi no converge tras %d iteraciones '
                '(máximo %d): fi=%.3f, asol=%.4f, angulo=%.4f, c=%.4f, '
                'deltaA=%.4f, deltaC=%.6f' %
                (ies, il['ies'], fi, asol, angulo, c, deltaA, deltaC)
            )
        a1 = angulo
        c1 = c
        a2 = s.buscar_ang(seccion, x, y, c1, a1)
        c2 = calc_d(seccion, a2)/(1+es/vcc['defConc'])
        a3 = s.buscar_ang(seccion, x, y, c2, a2)
        c3 = calc_d(seccion, a3)/(1+es/vcc['defConc'])
        deltaA = abs(a3-a2)
        deltaC = abs(c3-c2)
        # print('a1=%.4f a2=%.4f a3=%.4f' % (a1, a2, a3))
        # print('c1=%.4f c2=%.4f c3=%.4f' % (c1, c2, c3))
        # print('deltaA=%.4f deltaC=%.4f' % (deltaA, deltaC))
        if (abs(a3-a1) < il['errA']) and (abs(c3-c1) < il['errC']):
            angulo = (a3+a2)/2
            c = (c3+c2)/2
        else:
            angulo = a3
            c = c3
        ies = ies+1
        # breakpoint()
        # print('ies=', ies)
    return s.PuntoResult(angulo, c)


def vertical(seccion, asol, sv=3):
    if isinstance(sv, (bool, np.bool_)) or not isinstance(sv, Integral) or sv <= 0:
        raise ValueError('vertical: sv debe ser un entero mayor que cero')
    if not _es_real_finito(asol):
        raise ValueError('vertical: asol debe ser finito')
    # sv = 3  # factor para suavisar la curva
    c, fipmm = [], []
    x, y = cos(radians(asol)), sin(radians(asol))
    c.append(1000000)
    rpmax = (vcc['ficomp']*s.Pnmax(seccion), 0, 0, vcc['ficomp'])  # ; print('rpmax')
    punto_max = s.buscar_punto(seccion, rpmax[0], x, y)
    amax, cmax = punto_max.angulo, punto_max.c
    punto_compresion = buscar_punto_with_fi(
        seccion, vcc['ficomp'], asol, angulo=amax, c=0.7*cmax
    )
    acom, ccom = punto_compresion.angulo, punto_compresion.c
    punto_traccion = buscar_punto_with_fi(
        seccion, vcc['fitracc'], asol, angulo=amax, c=0.9*ccom
    )
    atra, ctra = punto_traccion.angulo, punto_traccion.c
    punto_cero = s.buscar_punto(seccion, 0, x, y)
    a0, c0 = punto_cero.angulo, punto_cero.c
    c.extend(np.arange(cmax, ccom, -(cmax-ccom)/sv))
    if c[-1]-ccom < 0.0005:
        c.pop(-1)
    c.extend(np.arange(c[-1]-(c[-1]-ccom)/sv, ccom, -(c[-1]-ccom)/sv))
    if c[-1]-ccom < 0.0005:
        c.pop(-1)
    c.extend(np.arange(ccom, ctra, -(ccom-ctra)/2/sv))
    if c[-1]-ctra < 0.0005:
        c.pop(-1)
    if c0 > ctra:
        c0 = 2*ctra/3
    c.extend(np.arange(ctra, c0, -(ctra-c0)/sv))
    if c[-1]-c0 < 0.0005:
        c.pop(-1)
    c.extend(np.arange(c0, 0, -(c0-0)/sv))
    if c[-1] < 0.005:
        c.pop(-1)
    c.append(0)
    fipmm.append(rpmax)
    # se podría reducir la cantidad de iteraciones de buscar_ang si
    # cada iteración inicia desde el último ángulo encontrado
    # print('c')
    # print(c)
    a = amax
    for i in range(1, sv*6):
        a = s.buscar_ang(seccion, x, y, c[i], a)
        res = s.fi_result(seccion, a, c[i])
        fipmm.append((res.phi_F, res.phi_FxX, res.phi_FxY, res.phi))
    res = s.fi_result(seccion, 0, s.profundidad_minima(seccion, 0))
    fipmm.append((res.phi_F, res.phi_FxX, res.phi_FxY, res.phi))
    return fipmm


# cálculo de n en la ecuación x^n+y^n=1 donde y^n=k*x^n
#  n = log(1/(1+k))/log(x)
#  k^c = 1+k
#  c = -log(x)/log(y/x)
def n_fatcircle(x, y):
    if (
        not _es_real_finito(x)
        or not _es_real_finito(y)
        or not (0 < x < 1.0 and 0 < y < 1.0)
        or x+y < 1.0
    ):
        raise ValueError('n_fatcircle: X o Y están fuera del rango')
    if x == y:
        return log(0.5)/log(x)
    c = -log(x)/log(y/x)
    k = 1
    iteration = 0
    for iteration in range(1, il['infat']+1):
        error = k**c-k-1
        if abs(error) <= 0.001:
            return log(1/(1+k))/log(x)

        derivative = c*k**(c-1)-1
        if abs(derivative) < 1e-12:
            raise RuntimeError(
                'n_fatcircle: derivada cercana a cero; '
                'x=%.6f, y=%.6f, c=%.6f, k=%.6f, error=%.6f, '
                'derivada=%.6f, iteracion=%d' %
                (x, y, c, k, error, derivative, iteration)
            )

        next_k = k-error/derivative
        if not isfinite(next_k) or next_k <= 0:
            raise RuntimeError(
                'n_fatcircle: iteracion produjo un k invalido; '
                'x=%.6f, y=%.6f, c=%.6f, k=%.6f, next_k=%.6f, '
                'error=%.6f, derivada=%.6f, iteracion=%d' %
                (x, y, c, k, next_k, error, derivative, iteration)
            )
        k = next_k

    raise RuntimeError(
        'n_fatcircle no converge; iteracion=%d/%d: '
        'x=%.6f, y=%.6f, c=%.6f, k=%.6f, error=%.6f' %
        (iteration, il['infat'], x, y, c, k, error)
    )


class FiMnCardinal(NamedTuple):
    Mx_0: float
    My_90: float
    Mx_180: float
    My_270: float


def fiMn_cardinal(seccion, Pu, simetria='doble'):
    if simetria not in ('doble', 'ejeX', 'ejeY', 'ninguna'):
        raise ValueError('fiMn_cardinal: simetría no definida')
    fiMn = [0, 0, 0, 0]
    punto = s.buscar_punto(seccion, Pu, 1, 0)
    fiMn[0] = s.fi_result(seccion, punto.angulo, punto.c).phi_FxX
    punto = s.buscar_punto(seccion, Pu, 0, 1)
    fiMn[1] = s.fi_result(seccion, punto.angulo, punto.c).phi_FxY
    if simetria == 'doble':
        fiMn[2] = -fiMn[0]
        fiMn[3] = -fiMn[1]
        return FiMnCardinal(*fiMn)
    elif simetria == 'ejeX':
        punto = s.buscar_punto(seccion, Pu, -1, 0)
        fiMn[2] = s.fi_result(seccion, punto.angulo, punto.c).phi_FxX
        fiMn[3] = -fiMn[1]
        return FiMnCardinal(*fiMn)
    elif simetria == 'ejeY':
        fiMn[2] = -fiMn[0]
        punto = s.buscar_punto(seccion, Pu, 0, -1)
        fiMn[3] = s.fi_result(seccion, punto.angulo, punto.c).phi_FxY
        return FiMnCardinal(*fiMn)
    elif simetria == 'ninguna':
        punto = s.buscar_punto(seccion, Pu, -1, 0)
        fiMn[2] = s.fi_result(seccion, punto.angulo, punto.c).phi_FxX
        punto = s.buscar_punto(seccion, Pu, 0, -1)
        fiMn[3] = s.fi_result(seccion, punto.angulo, punto.c).phi_FxY
        return FiMnCardinal(*fiMn)


def n_fatcircle_45(seccion, Pu, Mx, My):
    if (
        not _es_real_finito(Mx)
        or not _es_real_finito(My)
        or Mx == 0
        or My == 0
    ):
        raise ValueError('n_fatcircle_45: Mx y My deben ser finitos y no nulos')
    punto = s.buscar_punto(seccion, Pu, Mx, My)
    res = s.fi_result(seccion, punto.angulo, punto.c)
    ratio = res.phi_FxX/Mx
    if not _es_real_finito(ratio) or not 0 < ratio < 1:
        raise ValueError(
            'n_fatcircle_45: la razón entre momento calculado y objetivo '
            'debe estar estrictamente entre cero y uno'
        )
    return log(0.5)/log(ratio)


# div   : cantidad de divisiones en un cuadrante de curva
# Mx_0, My_90, Mx_180, My_270: momentos nominales reducidos por phi en cada dirección
def fatcircle(seccion, div, angi, angf, Pu, M=None):
    _validar_intervalo_curva('fatcircle', div, angi, angf)
    if M is None:
        M = fiMn_cardinal(seccion, Pu)
    else:
        try:
            cardinales = tuple(M)
        except TypeError as exc:
            raise ValueError(
                'fatcircle: M debe contener cuatro momentos cardinales'
            ) from exc
        if not cardinales:
            M = fiMn_cardinal(seccion, Pu)
        elif len(cardinales) != 4:
            raise ValueError(
                'fatcircle: M debe contener cuatro momentos cardinales'
            )
        else:
            M = FiMnCardinal(*cardinales)
    if any(not _es_real_finito(valor) for valor in M):
        raise ValueError('fatcircle: los momentos cardinales deben ser finitos')
    if not (
        M.Mx_0 > 0
        and M.My_90 > 0
        and M.Mx_180 < 0
        and M.My_270 < 0
    ):
        raise ValueError(
            'fatcircle: los momentos cardinales deben tener signos '
            'positivos en 0°/90° y negativos en 180°/270°'
        )
    angi = angi % 360  # angulo de reacción donde inicia la curva
    angf = angf % 360  # angulo de reacción donde finaliza la curva
    if angf-angi <= 0:
        angf = angf + 360
    a = radians(angi)
    da = radians(90/div)
    angf = radians(angf)
    fiMn = []

# aún se puede mejorar la distribución de los puntos para que se concentre
# en los extremos y en el medio.

    quadrants = (
    (n_fatcircle_45(seccion, Pu, M.Mx_0, M.My_90), M.Mx_0, M.My_90),
    (n_fatcircle_45(seccion, Pu, M.Mx_180, M.My_90), M.Mx_180, M.My_90),
    (n_fatcircle_45(seccion, Pu, M.Mx_180, M.My_270), M.Mx_180, M.My_270),
    (n_fatcircle_45(seccion, Pu, M.Mx_0, M.My_270), M.Mx_0, M.My_270),
    )
    while a <= angf:
        angle = a % (2*pi)
        if angle < pi/2:
            n, mx, my = quadrants[0]
        elif angle < pi:
            n, mx, my = quadrants[1]
        elif angle < 3*pi/2:
            n, mx, my = quadrants[2]
        else:
            n, mx, my = quadrants[3]
        x = 1/(1+abs(tan(a)))**(1/n)
        y = (1-x**n)**(1/n)
        # print('fatcircle a=%.2f x=%.3f y=%.4f n=%.2f' % (degrees(a), x, y, n))
        fiMn.append([x*mx, y*my])
        a = a+da
    return fiMn


def h_ang_sol(seccion, div, angi, angf, Pu):
    _validar_intervalo_curva('h_ang_sol', div, angi, angf)
    # angi = angi % 360  # angulo de reacción donde inicia la curva
    # angf = angf % 360  # angulo de reacción donde finaliza la curva
    if angf-angi <= 0:
        angf = angf + 360
    ar = radians(angi)
    da = radians(90/div)
    angf = radians(angf)
    fiMn = []
    punto = s.buscar_punto(seccion, Pu, cos(ar), sin(ar))
    a, c = punto.angulo, punto.c
    res = s.fi_result(seccion, a, c)
    fiMn.append((res.phi_FxX, res.phi_FxY))
    ar = ar+da
    while ar <= angf:
        # print('h_ang_sol a=%.2f ar=%.2f c=%.2f' % (a, degrees(ar), c))
        # breakpoint()
        punto = s.buscar_punto(seccion, Pu, cos(ar), sin(ar), c=c)
        a, c = punto.angulo, punto.c
        res = s.fi_result(seccion, a, c)
        fiMn.append((res.phi_FxX, res.phi_FxY))
        ar = ar+da
    return fiMn


def h_ang_ejeN(seccion, div, angi, angf, Pu):
    _validar_intervalo_curva('h_ang_ejeN', div, angi, angf)
    # angi = angi % 360  # angulo de reacción donde inicia la curva
    # angf = angf % 360  # angulo de reacción donde finaliza la curva
    if angf-angi <= 0:
        angf = angf + 360
    a = angi
    da = 90/div
    angf = angf
    fiMn = []
    c = s.buscar_c(seccion, Pu, a)
    res = s.fi_result(seccion, a, c)
    fiMn.append((res.phi_FxX, res.phi_FxY))
    a = a+da
    while a <= angf:
        c = s.buscar_c(seccion, Pu, a, c)
        res = s.fi_result(seccion, a, c)
        fiMn.append((res.phi_FxX, res.phi_FxY))
        a = a+da
    return fiMn


def horizontal(seccion, Pu, metodo='fatcircle', div=10, angi=0, angf=360):
    MxMy = {
        'fatcircle': fatcircle,
        'ang_sol': h_ang_sol,
        'ang_eje': h_ang_ejeN
    }.get(metodo)
    if MxMy is None:
        raise ValueError('Método de curva horizontal no definida')
    angi = angi % 360  # angulo de reacción donde inicia la curva
    angf = angf % 360  # angulo de reacción donde finaliza la curva
    return MxMy(seccion, div, angi, angf, Pu)
