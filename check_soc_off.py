from nwkp6._physconstants import h2su2m0
from nwkp6._materialparams import kpparams_SiGex

def generate_params(x):
    p = kpparams_SiGex(x)
    lu1 = p['lu1']
    lu2 = 0.0
    lu3 = 0.0
    deltaso = 0.0

    L = (-lu1 - 4. * lu2 - 1.) * h2su2m0
    M = (2. * lu2 - lu1 - 1.) * h2su2m0
    Nm = M
    Np = (- 6. * lu3 - (2. * lu2 - lu1 - 1.)) * h2su2m0
    N = Np + Nm

    return {
        'deltaso': deltaso,
        'lu1': lu1,
        'lu2': lu2,
        'lu3': lu3,
        'L': L,
        'M': M,
        'Nm': Nm,
        'Np': Np,
        'N': N,
        'alc': p['alc']
    }

print("xSiGe_1:")
print(generate_params(0.5))

print("xSiGe_2:")
print(generate_params(0.7))
