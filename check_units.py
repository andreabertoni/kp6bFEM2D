from nwkp6._materialparams import kpparams_SiGex

print("SiGe 0.5")
params1 = kpparams_SiGex(0.5)
for k, v in params1.items():
    print(f"{k}: {v}")
