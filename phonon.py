import numpy as np
import matplotlib.pyplot as plt

# 1. 读取 C++ 导出的功率谱矩阵 (行: 波矢 q, 列: 频率 omega)
data = np.loadtxt("phonon_dispersion.csv", delimiter=",")
N, N_omega = data.shape

# 2. 还原物理坐标轴 (与 C++ 参数保持一致: m=1.0, M=2.5, beta=1.0, a=1.0, s_dt=0.5, sample_num=1024)
m, M, beta, a = 1.0, 2.5, 1.0, 1.0
s_dt, sample_num = 0.5, 1024

q = np.linspace(-np.pi / a, np.pi / a, N, endpoint=False)
omega = 2.0 * np.pi * np.arange(N_omega) / (sample_num * s_dt)

# 3. 双原子链严格解析色散公式
term1 = beta * (1.0 / m + 1.0 / M)
term2 = beta * np.sqrt((1.0 / m + 1.0 / M)**2 - (4.0 * np.sin(q * a / 2.0)**2) / (m * M))
omega_op = np.sqrt(term1 + term2)  # 光学支
omega_ac = np.sqrt(term1 - term2)  # 声学支

# 4. 绘出二维对数功率谱热力图并叠画解析解
plt.figure(figsize=(8, 6))
plt.imshow(
    np.log10(data.T + 1e-12),
    aspect="auto",
    origin="lower",
    extent=[q[0], q[-1], omega[0], omega[-1]],
    cmap="inferno",
    vmin=-6, vmax=2
)
plt.colorbar(label=r"$\log_{10} S(q, \omega)$")

# 虚线叠画解析解对拍
plt.plot(q, omega_ac, "c--", lw=1.2, label="Analytical Acoustic")
plt.plot(q, omega_op, "w--", lw=1.2, label="Analytical Optical")

plt.ylim(0, 2.2)
plt.xlabel(r"Wavevector $q$ ($1/a$)")
plt.ylabel(r"Frequency $\omega$")
plt.title("1D Diatomic Lattice Phonon Dispersion")
plt.legend()
plt.tight_layout()
plt.savefig("phonon_dispersion.png", dpi=200)
plt.show()
