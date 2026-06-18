from nwkp6._materialparams import kpparams_SiGex
import ast

def kpparams_user(name):
    with open('examples/ex3/user_parameters.dict', 'r') as f:
        d = ast.literal_eval(f.read())
    return d[name]

p1 = kpparams_user('xSiGe_1')
print(p1)
