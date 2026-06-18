import re

with open('examples/ex3/main.py', 'r') as f:
    content = f.read()

content = content.replace('from nwkp6._materialparams import kpparams_db, kpparams_SiGex', 'from nwkp6._materialparams import kpparams_db, kpparams_SiGex\nimport ast\ndef kpparams_user(name):\n    with open("examples/ex3/user_parameters.dict", "r") as f:\n        d = ast.literal_eval(f.read())\n    return d[name]')

content = content.replace('pa1 = kpparams_SiGex(indata.xSiGealloy_input_1)', 'pa1 = kpparams_user("xSiGe_1")')
content = content.replace('pa2 = kpparams_SiGex(indata.xSiGealloy_input_2)', 'pa2 = kpparams_user("xSiGe_2")')

with open('examples/ex3/main.py', 'w') as f:
    f.write(content)
