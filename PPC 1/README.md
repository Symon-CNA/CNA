# Simulação do Movimento Adimensional de Partícula Esférica (Stokes e Oseen via RK4)

Este repositório contém a implementação em Python para a solução numérica da equação diferencial ordinária (EDO) que rege a dinâmica adimensional de uma partícula esférica sob os regimes de arrasto de **Stokes** ($Re \to 0$) e **Oseen** ($Re > 0$), utilizando o algoritmo de Runge-Kutta de 4ª Ordem (RK4).

---

## 📌 Descrição do Problema

A equação do movimento adimensional da partícula com termo de correção inercial de Oseen é modelada por:

$$\frac{dv^*}{dt^*} = \frac{1}{St} \left( 1 - v^* - \frac{3}{8} Re_s (v^*)^2 \right)$$

Onde:
* $t^*$: Tempo adimensional
* $v^*$: Velocidade adimensional da partícula
* $St$: Número de Stokes (representa a inércia da partícula em relação ao fluido)
* $Re_s$: Número de Reynolds de sedimentação (mensura o efeito das forças inerciais)

### Casos Limite
1. **Regime de Stokes ($Re_s = 0$):** Equação linear com solução analítica $v^*(t^*) = 1 - e^{-t^*/St}$.
2. **Regime de Oseen ($Re_s > 0$):** Equação do tipo Riccati com solução analítica exata determinada pelo parâmetro de velocidade limite $v^*_{\infty}$.

---

## 🛠️ Métodos Implementados

* **Método de Runge-Kutta de 4ª Ordem (RK4):** Integração temporal de alta precisão ($O(h^4)$) para avançar a velocidade a cada passo $h$.
* **Soluções Analíticas de Comparação:** Funções dedicadas para validação direta e cálculo de erros absolutos entre a aproximação numérica e a solução exata.
* **Estudos de Sensibilidade:**
  * Variação do Número de Stokes ($St = 0.1, 0.5, 1.0, 2.0$).
  * Análise de convergência por refinamento temporal (passos $h = 0.5, 0.2, 0.05, 0.01$).
  * Avaliação do efeito inercial ($Re_s = 0.0, 0.2, 0.5, 0.8, 1.0$) na velocidade terminal.

---

## 📂 Estrutura do Código

* `f_rhs(t, v, St, Res)`: Define o termo da direita ($f(t^*, v^*)$) da EDO adimensional.
* `solucao_analitica_stokes(t, St)`: Calcula a solução exata para $Re_s = 0$.
* `solucao_analitica_oseen(t, St, Res)`: Calcula a solução analítica via modelo de Riccati para $Re_s > 0$.
* `rk4_step(...)` & `resolver_simulacao(...)`: Executam a integração temporal via RK4.
* `analisar_stokes()`: Avalia o regime de Stokes e plota os gráficos comparativos.
* `analisar_refinamento()`: Testa o impacto da escolha do passo temporal $h$ na precisão do solver.
* `analisar_reynolds()`: Simula a redução da velocidade terminal à medida que $Re_s$ aumenta.

---

## 🚀 Como Executar

### Pré-requisitos
Instale as dependências necessárias no Python:

```bash
pip install matplotlib
