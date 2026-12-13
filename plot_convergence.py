import numpy as np
import matplotlib.pyplot as plt
#Plots the convergence study: max relative error vs cell length in log-log scale
#Data
data = np.loadtxt("convergence.txt")
h = data[:,1]                          #counting starts at 0!
err = data[:,2]
h = h*1e3
fig, ax = plt.subplots(figsize=(6, 4.5))
ax.plot(h,err,"o-", label = "FV")
#Plots the reference line with order 2 
C = err[0]/h[0]**2
err_ref = 0.5*C*h**2                   #0.5 before C it's just to translate the line
ax.plot(h, err_ref, "k--", label = "slope 2")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("h(mm)")
ax.set_ylabel("max relative error")
ax.legend()
ax.set_title("max relative error vs cell length with reference line")
fig.tight_layout()
fig.savefig("convergence.png", dpi=150)
for i in range(5):
 p = np.log(err[i]/err[i+1])/np.log(2)
 #print(p)
 print(f"observed order: {p:.2f}")          #rounds to 2 decimal places