#!/usr/bin/env python3
"""Иллюстрации к теории (docs/01_binding_theory.md): порядки величин в электростатике.

    python analysis/electrostatics_toy.py      # -> results/electrostatics_toy.png

Панели:
 1) энергия пары зарядов +1/-1 в вакууме, "белке" (eps = 4) и воде (eps = 78.5);
    в воде также с экранированием солью (Дебай-Хюккель, 0.15 M);
 2) цена десольватации по Борну: перенос заряда из воды в среду с eps = 2 или 4;
 3) длина Дебая в зависимости от ионной силы.
Все формулы приближённые (точечные заряды, однородная среда) и нужны
только для оценки масштабов.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

K_COUL = 332.06     # ккал/моль * Å / e^2  (e^2 / 4 pi eps0)
KT = 0.593          # ккал/моль при 298 K
EPS_W = 78.5


def coulomb(r, eps, q1=1, q2=-1):
    return K_COUL * q1 * q2 / (eps * r)


def debye_length(ionic_strength):
    """нм, водный раствор 1:1 электролита, 25 °C."""
    return 0.304 / np.sqrt(ionic_strength)


def born(radius, eps_from=EPS_W, eps_to=4.0, q=1):
    """Изменение энергии сольватации иона при переносе eps_from -> eps_to, ккал/моль."""
    return K_COUL * q**2 / (2 * radius) * (1 / eps_to - 1 / eps_from)


def main():
    os.makedirs("results", exist_ok=True)
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))

    r = np.linspace(2.5, 15, 300)     # Å
    for eps, lab in [(1, "вакуум, ε=1"), (4, "«белок», ε=4"), (EPS_W, "вода, ε=78.5")]:
        ax[0].plot(r, coulomb(r, eps), label=lab)
    lam = debye_length(0.15) * 10    # Å
    ax[0].plot(r, coulomb(r, EPS_W) * np.exp(-r / lam), "--",
               label=f"вода + 0.15 M соли (λD = {lam / 10:.2f} нм)")
    ax[0].axhline(-KT, color="gray", lw=0.8, ls=":")
    ax[0].text(15, -KT, " −kT", va="center", fontsize=8, color="gray")
    ax[0].set_ylim(-30, 1)
    ax[0].set_xlabel("расстояние между зарядами, Å")
    ax[0].set_ylabel("энергия, ккал/моль")
    ax[0].set_title("Пара зарядов +1 / −1")
    ax[0].legend(fontsize=8)

    a = np.linspace(1.5, 4, 100)
    for eps_to in (2, 4, 10):
        ax[1].plot(a, born(a, eps_to=eps_to), label=f"вода → ε={eps_to}")
    ax[1].set_xlabel("эффективный радиус заряженной группы, Å")
    ax[1].set_ylabel("ΔG десольватации, ккал/моль")
    ax[1].set_title("Цена «вытаскивания» заряда из воды (Борн)")
    ax[1].legend(fontsize=8)

    ionic = np.logspace(-3, 0, 100)
    ax[2].semilogx(ionic, debye_length(ionic))
    for i in (0.01, 0.15):
        ax[2].plot(i, debye_length(i), "o")
        ax[2].annotate(f"{i} M: {debye_length(i):.2f} нм", (i, debye_length(i)),
                       textcoords="offset points", xytext=(8, 5), fontsize=8)
    ax[2].set_xlabel("ионная сила, M")
    ax[2].set_ylabel("длина Дебая, нм")
    ax[2].set_title("Экранирование солью")

    fig.tight_layout()
    fig.savefig("results/electrostatics_toy.png", dpi=150)

    print("Опорные числа (298 K):")
    for eps in (1, 4, EPS_W):
        print(f"  пара ±1 на 4 Å, ε = {eps:>5}: {coulomb(4.0, eps):8.1f} ккал/моль")
    print(f"  то же в воде с 0.15 M соли:  {coulomb(4.0, EPS_W) * np.exp(-4 / lam):8.2f} ккал/моль")
    print(f"  Борн, r = 2 Å, вода -> ε=4:   {born(2.0):8.1f} ккал/моль")
    print(f"  длина Дебая при 0.15 M:      {debye_length(0.15):8.2f} нм")
    print(f"  kT:                          {KT:8.2f} ккал/моль")
    print("График: results/electrostatics_toy.png")


if __name__ == "__main__":
    main()
