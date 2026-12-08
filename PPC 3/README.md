# Simulação Numérica de Condução de Calor Unidimensional Transiente (1D)

Este repositório contém uma implementação em Python para a solução numérica da equação de difusão de calor unidimensional em regime transiente, com e sem geração interna de calor, utilizando o método de Diferenças Finitas com Esquema Implícito e o Algoritmo de Thomas.

## 📌 Descrição do Problema

A equação da condução de calor unidimensional transiente é dada por:

$$\frac{\partial T}{\partial t} = \alpha \frac{\partial^2 T}{\partial x^2} + \frac{\dot{q}}{\rho c_p}$$

Onde:
* $T(x,t)$: Campo de temperatura $[K]$
* $\alpha$: Difusividade térmica $[m^2/s]$ ($\alpha = \frac{k}{\rho c_p}$)
* $k$: Condutividade térmica $[W/(m\cdot K)]$
* $\rho$: Massa específica $[kg/m^3]$
* $c_p$: Calor específico $[J/(kg\cdot K)]$
* $\dot{q}$: Taxa de geração volumétrica de calor $[W/m^3]$

### Condições de Contorno
1. **Simetria / Isolamento ($x = 0$):** Fluxo radiativo/convectivo nulo (Condição Adiabática).
   $$\left. \frac{\partial T}{\partial x} \right|_{x=0} = 0$$
2. **Convecção ($x = L$):** Troca térmica com fluido externo a temperatura $T_{\infty}$ e coeficiente de convecção $h$.
   $$-k \left. \frac{\partial T}{\partial x} \right|_{x=L} = h (T(L, t) - T_{\infty})$$

---

## 🛠️ Métodos Numéricos Implementados

1. **Discretização Implícita:** Esquema numérico incondicionalmente estável para integração no tempo.
2. **Algoritmo de Thomas (TDMA):** Solver direto otimizado para a resolução do sistema linear tridiagonal $O(n)$ resultante da discretização.
3. **Validação Analítica:** Cálculo das raízes da equação transcendental $\lambda \tan(\lambda) = Bi$ (onde $Bi$ é o Número de Biot) para comparação do perfil numérico com a solução exata via série de Fourier.

---

## 📂 Estrutura do Código

* `thomas_algorithm(lower, diag, upper, rhs)`: Solver para sistemas tridiagonais.
* `solve_heat_1d_no_generation(...)`: Solucionador transiente sem termo fonte.
* `exact_solution_no_generation(...)`: Calcula a solução analítica via Séries de Fourier.
* `solve_heat_1d_with_generation(...)`: Solucionador transiente com inclusão de geração volumétrica de calor $\dot{q}$.
* **Estudo de Caso:** Aplicação do modelo para um cenário simplificado de uma barra combustível de $UO_2$ (Dióxido de Urânio) submetida a alta geração de calor volumétrico e convecção forçada.

---

## 🚀 Como Executar

### Pré-requisitos
Certifique-se de ter as seguintes bibliotecas instaladas:
```bash
pip install numpy matplotlib ipython
