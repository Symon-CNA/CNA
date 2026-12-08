# Programa para Casa #4 — Otimização Multidimensional

**Disciplina:** Cálculo Numérico Aplicado  
**Professor:** Prof. Dr. Rafael Gabler Gontijo  
**Aluno:** Symon Souza da Silva — 242004312  

---

## 📌 Descrição do Projeto

Este projeto tem como objetivo implementar e comparar dois métodos de otimização multidimensional sem restrições aplicados à maximização da mesma função objetivo:

1. **Método do Aclive Máximo (*Steepest Ascent*)**
2. **Método dos Gradientes Conjugados de Fletcher-Reeves**

Ambos os métodos utilizam o mesmo procedimento de busca unidimensional baseado em **interpolação quadrática de três pontos** para determinação do tamanho de passo otimizado a cada iteração.

---

## 🚀 Métodos Implementados

* **Aclive Máximo:** Método de primeira ordem que busca a direção de maior crescimento da função utilizando o vetor gradiente local ($\nabla f$).
* **Gradientes Conjugados (Fletcher-Reeves):** Método iterativo que melhora a convergência em relação ao Aclive Máximo ao utilizar direções de busca conjugadas, minimizando o efeito de "ziguezague" em superfícies estreitas.
* **Busca Unidimensional (Interpolação Quadrática):** Algoritmo de busca em linha de três pontos para encontrar o tamanho de passo $\alpha$ ótimo a cada iteração.

---

## 🛠️ Tecnologias e Bibliotecas Utilizadas

* **Python 3**
* **NumPy:** Manipulação matricial e operações vetoriais
* **Matplotlib / SciPy:** Visualização de dados e análise numérica

---

## ✒️ Autor

* **Symon Souza da Silva** — Matrícula: 242004312  
* Universidade de Brasília (UnB) — Faculdade de Tecnologia (FT)  
* Departamento de Engenharia Mecânica (ENM)
