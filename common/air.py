"""
Moist-air properties (shared by all teams).
rho: CIPM-2007 equation for the density of moist air (Picard et al., Metrologia 45 (2008) 149),
     with x_CO2 = 0.0004, enhancement factor and compressibility factor Z.
mu : Sutherland law for dry air (moisture effect on viscosity < 1 %, neglected); nu = mu/rho.
"""
import math

def saturation_vapour_pressure(T_K):
    A, B, C, D = 1.2378847e-5, -1.9121316e-2, 33.93711047, -6.3431645e3
    return math.exp(A*T_K**2 + B*T_K + C + D/T_K)            # Pa

def enhancement_factor(p, t):
    return 1.00062 + 3.14e-8*p + 5.6e-7*t**2

def compressibility(p, T_K, xv):
    t = T_K - 273.15
    a0, a1, a2 = 1.58123e-6, -2.9331e-8, 1.1043e-10
    b0, b1, c0, c1 = 5.707e-6, -2.051e-8, 1.9898e-4, -2.376e-6
    d, e = 1.83e-11, -0.765e-8
    return 1 - p/T_K*(a0 + a1*t + a2*t**2 + (b0 + b1*t)*xv + (c0 + c1*t)*xv**2) + (p/T_K)**2*(d + e*xv**2)

def moist_air_density(T_C, RH_pct, p_hPa, x_co2=0.0004):
    T = T_C + 273.15; p = p_hPa*100.0
    xv = RH_pct/100.0*enhancement_factor(p, T_C)*saturation_vapour_pressure(T)/p
    Ma = (28.96546 + 12.011*(x_co2 - 0.0004))*1e-3           # kg/mol
    Mv, R = 18.01528e-3, 8.314472
    Z = compressibility(p, T, xv)
    return p*Ma/(Z*R*T)*(1 - xv*(1 - Mv/Ma))

def dynamic_viscosity(T_C):
    T = T_C + 273.15
    return 1.458e-6*T**1.5/(T + 110.4)

def kinematic_viscosity(T_C, RH_pct, p_hPa):
    return dynamic_viscosity(T_C)/moist_air_density(T_C, RH_pct, p_hPa)

if __name__ == '__main__':
    for lab, T, RH, p in [('standard', 15, 60, 1013.25), ('dry ISA', 15, 0, 1013.25), ('hot humid', 40, 80, 1005),
                          ('cold dry', -10, 30, 1025), ('monsoon', 27, 100, 1000), ('cyclone', 28, 95, 960),
                          ('shamal', 45, 15, 1000)]:
        print(f'{lab:10s} rho = {moist_air_density(T, RH, p):.4f} kg/m3   nu = {kinematic_viscosity(T, RH, p):.3e} m2/s')
