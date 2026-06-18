import ast
import pprint

with open('examples/ex3/user_parameters.dict', 'r') as f:
    content = f.read()

d = ast.literal_eval(content)
pprint.pprint(d)
