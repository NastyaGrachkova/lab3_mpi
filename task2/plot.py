# Графики времени, ускорения и эффективности по results.csv
# Ускорение S = T(1) / T(p), эффективность E = S / p
import csv
from collections import defaultdict
import matplotlib.pyplot as plt

t = defaultdict(dict)
with open("results.csv") as f:
    for r in csv.DictReader(f):
        t[int(r["n"])][int(r["p"])] = float(r["time"])

fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
for n in sorted(t):
    ps = sorted(t[n])
    times = [t[n][p] for p in ps]
    s = [t[n][1] / t[n][p] for p in ps]
    e = [s[i] / ps[i] for i in range(len(ps))]
    ax[0].plot(ps, times, "o-", label=f"n = {n}")
    ax[1].plot(ps, s, "o-", label=f"n = {n}")
    ax[2].plot(ps, e, "o-", label=f"n = {n}")
ps_all = sorted({p for n in t for p in t[n]})
ax[1].plot(ps_all, ps_all, "k--", label="идеальное")
for a, title, yl in zip(ax, ["Время выполнения", "Ускорение", "Эффективность"],
                        ["время, с", "S = T1 / Tp", "E = S / p"]):
    a.set_title(title); a.set_xlabel("число процессов p"); a.set_ylabel(yl)
    a.set_xticks(ps_all); a.grid(alpha=.3); a.legend()
ax[0].set_yscale("log")
plt.tight_layout()
plt.savefig("cannon_plots.png", dpi=150)
print("сохранено в cannon_plots.png")
