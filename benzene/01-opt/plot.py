#!/usr/bin/env python3

import sys
import numpy as np
import matplotlib.pyplot as plt

energy, total, fc, ht = np.loadtxt(sys.argv[1], skiprows=1).T

plt.figure(figsize=(6, 4))
plt.plot(energy, total, label="Total")
plt.plot(energy, fc, label="Franck-Condon")
plt.plot(energy, ht, "--", label="Herzberg-Teller")

plt.xlabel("Wavenumber (cm$^{-1}$)")
plt.ylabel("Molar extinction coefficient (L mol$^{-1}$ cm$^{-1}$)")
plt.legend()
plt.xlim(40000, 52000)
plt.tight_layout()
plt.savefig(sys.argv[2], dpi=300)
