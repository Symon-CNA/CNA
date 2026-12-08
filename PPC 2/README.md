# PPC 2 – Método de Bairstow, Análise Sistemática e Fractais

Este repositório contém a resolução do projeto prático **PPC 2**, focado na implementação computacional do **Método de Bairstow** em Python para a determinação de raízes (reais e complexas conjugadas) de polinômios de grau arbitrário. 

O trabalho abrange desde a validação numérica do algoritmo até a análise física de um sistema dinâmico (APC2) e a geração do **Fractal de Bairstow** no plano $(\tau_0, s_0)$ via código vetorizado com `NumPy` e `Matplotlib`.

---

## 📌 Objetivos do Trabalho

1. **Implementação do Método de Bairstow:** Algoritmo genérico com suporte a raízes complexas conjugadas via divisão sintética secundária e Newton-Raphson 2D.
2. **Validação Numérica:** Teste com polinômio de 7ª ordem com raízes conhecidas.
3. **Análise de Convergência:** Estudo do impacto do palpite inicial $(r_0, s_0)$ na estabilidade do método.
4. **Aplicação à APC2 (Sistema Dinâmico):** Resolução do polinômio característico de 4ª ordem para obtenção dos autovalores ($\lambda$).
5. **Interpretação Física:** Análise de estabilidade, taxa de amortecimento ($\zeta$) e frequência natural de oscilação ($\omega_n$).
6. **Varredura no Plano 2D:** Mapeamento do número de iterações necessárias para a convergência em uma grade do plano $(r_0, s_0)$.
7. **Construção do Fractal de Bairstow:** Geração de gráfico em alta resolução e escala logarítmica detalhando as bacias de atração do método.

---

## 🛠️ Requisitos de Implementação

- **Zero Bibliotecas de Integração/Solvers Prontos:** O método numérico foi construído do zero a partir de princípios fundamentais (matrizes 2x2, matriz Jacobiana e Regra de Cramer).
- **Vetorização Própria:** Utilização das estruturas de matrizes e vetores do `NumPy` para a varredura e geração eficiente do fractal.
- **Visualização Clara:** Apresentação detalhada dos autovalores e exportação dos gráficos das bacias de atração em alta resolução (300 DPI).

---

## 📐 Estrutura do Código

O script principal é estruturado em orientações funcionais e de classes:

- **`BairstowSolver` (Classe):**
- **`bairstow_step(a, r, s)`: Executa o passo iterativo do Newton-Raphson para ajustar os coeficientes $(r, s)$ do divisor quadrático $D(x) = x^2 - rx - s$.**
- **`solve(a, r0, s0)`: Realiza a deflação polinomial iterativa até extrair todas as raízes do polinômio.**
- **`validate_solver()`:** Função de validação com o polinômio de 7ª ordem $P(x) = (x+3)(x+1)(x-2)(x-4)(x+5)(x^2 - 2x + 5)$.
- **`analyze_dynamic_system()`:** Resolve o polinômio da APC2:
  $$P(\lambda) = 2.0\lambda^4 + 0.9\lambda^3 + 7.16\lambda^2 + 0.9\lambda + 2.0 = 0$$
- **`generate_bairstow_fractal()`:** Rotina vetorizada que calcula a velocidade de convergência de uma grade de $800 \times 800$ pontos no plano $(r_0, s_0)$ e gera a figura `bairstow_fractal_corrigido.png`.

---

## 🚀 Como Executar

### Pré-requisitos

Certifique-se de ter o Python 3.x instalado juntamente com as seguintes bibliotecas:

```bash
pip install numpy matplotlib
