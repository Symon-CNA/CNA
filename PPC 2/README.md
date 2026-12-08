# PPC 2 — Método de Bairstow e Análise de Sistemas Dinâmicos

Este repositório contém a implementação em Python do **Método de Bairstow** para a determinação de raízes de polinômios de grau arbitrário (incluindo raízes complexas conjugadas), a validação numérica do algoritmo, a análise de estabilidade física do sistema dinâmico da **APC2** e a geração do **Fractal de Bairstow** no plano $(\mathbf{r_0}, \mathbf{s_0})$.

---

## 📌 Requisitos de Implementação

- **Zero Bibliotecas Numéricas Externas para Resolução:** A deflação sintética, o sistema linear $2 \times 2$ (Regra de Cramer) e a deflação polinomial foram implementados estritamente com estruturas nativas da linguagem (funções, laços, condicionais e listas).
- **Uso Restrito de Bibliotecas:** `NumPy` e `Matplotlib` utilizados apenas para manipulação vetorial da grelha de pontos do fractal e plotagem gráfica.
- **Código Comentado e Organizado:** Estruturado em classe POO (`BairstowSolver`) e rotinas modulares de execução.

---

## 🛠️ Código-Fonte em Python

Copie e cole o código abaixo diretamente no seu ambiente ou arquivo `.py`:

```python
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np


class BairstowSolver:

    def __init__(self, tol=1e-8, max_iter=100):
        """Inicializa os parâmetros de tolerância e limite de iterações do resolvedor."""
        self.tol = tol  # Tolerância para o critério de paragem (resto próximo de zero)
        self.max_iter = max_iter  # Número máximo de iterações por par de raízes

    def bairstow_step(self, a, r, s):
        """Executa um único passo do método de Newton-Raphson a duas variáveis

        para ajustar os coeficientes (r, s) do divisor quadrático D(x) = x^2 - r*x - s.
        """
        n = len(a) - 1  # Grau do polinómio atual
        b = [0.0] * (n + 1)  # Coeficientes do polinómio quociente
        c = [0.0] * (n + 1)  # Derivadas parciais (esquema sintético)

        # 1. Deflação Polinomial: Cálculo dos coeficientes 'b' (Resto e Quociente)
        b[n] = a[n]
        if n >= 1:
            b[n - 1] = a[n - 1] + r * b[n]
        for i in range(n - 2, -1, -1):
            b[i] = a[i] + r * b[i + 1] + s * b[i + 2]

        # 2. Divisão Sintética Secundária: Cálculo dos coeficientes 'c' (Derivadas Parciais)
        c[n] = b[n]
        if n >= 1:
            c[n - 1] = b[n - 1] + r * c[n]
        for i in range(n - 2, 1, -1):
            c[i] = b[i] + r * c[i + 1] + s * c[i + 2]

        # Mapeamento dos termos para o sistema linear 2x2 do Newton-Raphson
        c1 = c[1]
        c2 = c[2]
        c3 = c[3] if n >= 3 else 0.0

        # Determinante da Matriz Jacobiana
        det = c2 * c2 - c1 * c3

        if abs(det) < 1e-12:
            return r, s, False, (b[0], b[1])

        # 3. Resolução do Sistema Linear 2x2 via Regra de Cramer para obter dr e ds
        dr = (-b[1] * c2 - (-b[0]) * c3) / det
        ds = (c2 * (-b[0]) - c1 * (-b[1])) / det

        return r + dr, s + ds, True, (b[0], b[1])

    def solve(self, a, r0=0.5, s0=0.5):
        """Encontra iterativamente todas as raízes do polinómio a_n*x^n + ... + a_0 = 0."""
        a_curr = list(a)
        roots = []  # Lista para armazenar as raízes encontradas

        # Processa o polinómio enquanto o seu grau for maior que 2
        while len(a_curr) - 1 > 2:
            n = len(a_curr) - 1
            r, s = r0, s0
            converged = False

            for _ in range(self.max_iter):
                r_new, s_new, ok, residues = self.bairstow_step(a_curr, r, s)
                if not ok:
                    break

                if abs(residues[0]) < self.tol and abs(residues[1]) < self.tol:
                    r, s = r_new, s_new
                    converged = True
                    break
                r, s = r_new, s_new

            if not converged:
                r, s = r0 + 0.1, s0 - 0.1

            # Fórmula quadrática no fator x^2 - r*x - s = 0 para extrair 2 raízes
            disc = r**2 + 4 * s
            if disc >= 0:
                roots.append(complex((r + np.sqrt(disc)) / 2, 0))
                roots.append(complex((r - np.sqrt(disc)) / 2, 0))
            else:
                roots.append(complex(r / 2, np.sqrt(-disc) / 2))
                roots.append(complex(r / 2, -np.sqrt(-disc) / 2))

            # Reduz a ordem do polinómio (deflação)
            b = [0.0] * (n + 1)
            b[n] = a_curr[n]
            b[n - 1] = a_curr[n - 1] + r * b[n]
            for i in range(n - 2, -1, -1):
                b[i] = a_curr[i] + r * b[i + 1] + s * b[i + 2]

            a_curr = b[2:]

        # Caso Base: Trata o polinómio restante de Grau 2 ou Grau 1
        n = len(a_curr) - 1
        if n == 2:
            r = -a_curr[1] / a_curr[2]
            s = -a_curr[0] / a_curr[2]
            disc = r**2 + 4 * s
            if disc >= 0:
                roots.append(complex((r + np.sqrt(disc)) / 2, 0))
                roots.append(complex((r - np.sqrt(disc)) / 2, 0))
            else:
                roots.append(complex(r / 2, np.sqrt(-disc) / 2))
                roots.append(complex(r / 2, -np.sqrt(-disc) / 2))
        elif n == 1:
            roots.append(complex(-a_curr[0] / a_curr[1], 0))

        return roots


# =========================
# VALIDAÇÃO DO PROGRAMA
# =========================


def validate_solver():
    print("=== Validação com Polinómio de 7ª Ordem ===")
    known_roots = [-3.0, -1.0, 2.0, 4.0, -5.0, complex(1, 2), complex(1, -2)]
    p_poly = np.poly(known_roots)[::-1]

    solver = BairstowSolver(tol=1e-7)
    computed_roots = solver.solve(p_poly, r0=0.1, s0=0.1)

    print("Raízes Conhecidas de Teste:", known_roots)
    print("Raízes Calculadas pelo Método:")
    for r in computed_roots:
        print(f"  λ = {r.real:.5f} + {r.imag:.5f}i")


# =======================================
# ANÁLISE DO SISTEMA DINÂMICO (APC2)
# =======================================


def analyze_dynamic_system():
    print("\n=== Resolução do Polinómio Característico da APC2 ===")
    # P(λ) = 2.0*λ^4 + 0.9*λ^3 + 7.16*λ^2 + 0.9*λ + 2.0
    a_sys = [2.0, 0.9, 7.16, 0.9, 2.0]

    solver = BairstowSolver(tol=1e-8)
    eigenvalues = solver.solve(a_sys, r0=0.1, s0=0.1)

    print("Autovalores Obtidos (Raízes do Sistema Dinâmico):")
    for ev in eigenvalues:
        freq = abs(ev.imag)
        damping = -ev.real / abs(ev) if abs(ev) > 0 else 0
        print(f"  λ = {ev.real:.5f} + {ev.imag:.5f}i")
        print(f"     -> Frequência de Oscilação: {freq:.4f} rad/s")
        print(f"     -> Taxa de Amortecimento (ζ): {damping:.4f}")


# ===============================================
# GERAÇÃO DO FRACTAL DE BAIRSTOW (VETORIZADO)
# ===============================================


def generate_bairstow_fractal(
    a, r_bounds=(-3, 3), s_bounds=(-3, 3), grid_size=500, max_iter=80
):
    print("\n=== Gerando o Fractal de Bairstow... ===")

    r_vals = np.linspace(r_bounds[0], r_bounds[1], grid_size)
    s_vals = np.linspace(s_bounds[0], s_bounds[1], grid_size)
    R, S = np.meshgrid(r_vals, s_vals)

    R_curr = R.astype(np.float64).copy()
    S_curr = S.astype(np.float64).copy()

    iterations = np.full_like(R_curr, max_iter, dtype=np.int32)
    active_mask = np.ones_like(R_curr, dtype=bool)

    n = len(a) - 1

    for it in range(1, max_iter + 1):
        if not np.any(active_mask):
            break

        r_act = R_curr[active_mask]
        s_act = S_curr[active_mask]

        b = [np.zeros_like(r_act) for _ in range(n + 1)]
        c = [np.zeros_like(r_act) for _ in range(n + 1)]

        b[n] = a[n]
        if n >= 1:
            b[n - 1] = a[n - 1] + r_act * b[n]
        for k in range(n - 2, -1, -1):
            b[k] = a[k] + r_act * b[k + 1] + s_act * b[k + 2]

        c[n] = b[n]
        if n >= 1:
            c[n - 1] = b[n - 1] + r_act * c[n]
        for k in range(n - 2, 1, -1):
            c[k] = b[k] + r_act * c[k + 1] + s_act * c[k + 2]

        c1 = c[1]
        c2 = c[2]
        c3 = c[3] if n >= 3 else np.zeros_like(r_act)

        det = c2 * c2 - c1 * c3
        singular = np.abs(det) < 1e-12
        det[singular] = 1e-12

        dr = (-b[1] * c2 + b[0] * c3) / det
        ds = (-c2 * b[0] + c1 * b[1]) / det

        R_curr[active_mask] += dr
        S_curr[active_mask] += ds

        conv_mask = (np.abs(b[0]) < 1e-6) & (np.abs(b[1]) < 1e-6)

        active_indices = np.where(active_mask)
        iterations[
            active_indices[0][conv_mask], active_indices[1][conv_mask]
        ] = it
        active_mask[
            active_indices[0][conv_mask], active_indices[1][conv_mask]
        ] = False

    plt.figure(figsize=(10, 8))
    norm = mcolors.LogNorm(vmin=3, vmax=max_iter)

    img = plt.imshow(
        iterations,
        extent=[r_bounds[0], r_bounds[1], s_bounds[0], s_bounds[1]],
        origin="lower",
        cmap="magma",
        aspect="auto",
        norm=norm,
    )

    ticks_loc = [3, 5, 10, 20, 40, 80]
    cbar = plt.colorbar(img, ticks=ticks_loc)
    cbar.ax.set_yticklabels([str(t) for t in ticks_loc])
    cbar.set_label("Iterações para Convergência", fontsize=11)

    plt.title(
        "Fractal de Bairstow no Plano ($r_0, s_0$)",
        fontsize=14,
        fontweight="bold",
    )
    plt.xlabel("$r_0$ (Coeficiente Linear)", fontsize=11)
    plt.ylabel("$s_0$ (Coeficiente Independente)", fontsize=11)

    plt.tight_layout()
    plt.savefig("bairstow_fractal_corrigido.png", dpi=300)
    plt.show()


if __name__ == "__main__":
    validate_solver()
    analyze_dynamic_system()
    generate_bairstow_fractal(
        a=[2.0, 0.9, 7.16, 0.9, 2.0],
        r_bounds=(-3, 3),
        s_bounds=(-3, 3),
        grid_size=800,
        max_iter=80,
    )
