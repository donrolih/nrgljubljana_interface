import numpy as np
import matplotlib.pyplot as plt

t, tp, w = 0.25, -0.075, 0.1
ky = np.linspace(0, np.pi, 20001)
c = np.cos(ky)

for eta in (0.1, 0.01, 0.001):
    # The integral over kx in closed form, as a function of ky
    a, b = w + 1j * eta + 2 * t * c, 2 * t + 4 * tp * c
    plt.plot(ky / np.pi, abs(1 / (np.sqrt(a - b) * np.sqrt(a + b))), label=rf'$\eta = {eta}$')
plt.yscale('log')
plt.xlabel(r'$k_y / \pi$')
plt.ylabel(r'$|g(k_y)|$')
plt.legend()
plt.show()
