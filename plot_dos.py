import numpy as np
import matplotlib.pyplot as plt

# 1. 读取 CSV（跳过表头 E,g）
data = np.loadtxt("gDensity.csv", delimiter=",", skiprows=1)
E = data[:, 0]
g = data[:, 1]

# 归一化一下（可选）：让所有态加起来除以总态数和步长，变成标准的概率密度
dE = E[1] - E[0]
g_norm = g / (np.sum(g) * dE)

# 2. 画图
plt.figure(figsize=(8.5, 5.2))
plt.plot(E, g_norm, color="#1f77b4", linewidth=2.2, label="Numerical DOS ($N=200^3$)")
plt.fill_between(E, g_norm, color="#1f77b4", alpha=0.15)

# 3. 标出 E = -2 和 E = +2 的范霍夫奇点（马鞍点对应的拐点）
for e_vh in [-2.0, 2.0]:
    plt.axvline(e_vh, color="#d62728", linestyle="--", linewidth=1.2, alpha=0.8)
    plt.text(e_vh, plt.ylim()[1] * 0.92, f"van Hove\n$E={e_vh:+.0f}$",
             color="#d62728", ha="center", va="top", fontsize=9,
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#d62728", alpha=0.85))

plt.title("3D Simple Cubic Tight-Binding DOS")
plt.xlabel("Energy $E$")
plt.ylabel("Normalized Density of States $g(E)$")
plt.xlim(-6.2, 6.2)
plt.ylim(bottom=0)
plt.grid(True, linestyle=":", alpha=0.6)
plt.legend(loc="lower center")

plt.tight_layout()
plt.savefig("DOS_curve.png", dpi=200)
plt.show()
