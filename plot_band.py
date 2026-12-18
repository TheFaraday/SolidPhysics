import numpy as np
import matplotlib.pyplot as plt

# 1. 读取 CSV（自动跳过第一行表头 x,y,E）
data = np.loadtxt("BandStructure.csv", delimiter=",", skiprows=1)

kx_raw = data[:, 0]
ky_raw = data[:, 1]
E_raw = data[:, 2]

# 2. 根据你的 GramPace = 200 自动还原成二维网格 (N x N)
N = int(round(np.sqrt(len(E_raw))))
KX = kx_raw.reshape(N, N)
KY = ky_raw.reshape(N, N)
E = E_raw.reshape(N, N)

# 3. 创建并排的两个子图：左 3D 曲面，右 2D 等高线
fig = plt.figure(figsize=(13, 5.5))

# --- 左图：3D 能带曲面 ---
ax1 = fig.add_subplot(1, 2, 1, projection="3d")
surf = ax1.plot_surface(KX, KY, E, cmap="viridis", edgecolor="none", antialiased=True)
ax1.set_title(r"3D Energy Band Surface ($k_z = 0$)")
ax1.set_xlabel(r"$k_x$")
ax1.set_ylabel(r"$k_y$")
ax1.set_zlabel(r"$E(k_x, k_y, 0)$")
fig.colorbar(surf, ax=ax1, shrink=0.65, pad=0.1, label="Energy")

# --- 右图：2D 等能线热力图 ---
ax2 = fig.add_subplot(1, 2, 2)
cf = ax2.contourf(KX, KY, E, levels=30, cmap="viridis")
cs = ax2.contour(KX, KY, E, levels=12, colors="white", linewidths=0.5, alpha=0.7)
ax2.clabel(cs, inline=True, fontsize=8, fmt="%.1f")
ax2.set_title(r"2D Energy Contours ($k_z = 0$)")
ax2.set_xlabel(r"$k_x$")
ax2.set_ylabel(r"$k_y$")
ax2.set_aspect("equal")
fig.colorbar(cf, ax=ax2, shrink=0.85, label="Energy")

plt.tight_layout()
plt.savefig("BandStructure.png", dpi=200)
plt.show()
