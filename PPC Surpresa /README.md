# Resolução bidimensional de Condução de Calor por Diferenças Finitas (Gauss-Seidel)

Este repositório contém a implementação em Python de um solver numérico para a **equação de Laplace 2D** em estado estacionário, utilizando o método das **Diferenças Finitas** com a técnica iterativa de **Gauss-Seidel**.

---

## 📌 Descrição do Projeto

O código resolve a distribuição de temperatura em uma placa bidimensional discretizada em uma malha de $n \times n$ nós internos ($5 \times 5$). 

### Condições de Contorno
* **Borda Inferior:** $100.0^\circ\text{C}$
* **Bordas Superior, Esquerda e Direita:** $20.0^\circ\text{C}$ (Temperatura inicial/padrão)

O processo iterativo é executado até que o erro absoluto máximo entre iterações seja menor que a tolerância estipulada ($\text{tol} = 10^{-6}$) ou atinja o número máximo de iterações.

---

## 🛠️ Tecnologias Utilizadas

* **Python 3**
* **NumPy:** Criação, manipulação de matrizes e operações matriciais

---

## 💻 Como Executar

1. Certifique-se de ter o Python e a biblioteca `numpy` instalados:
   ```bash
   pip install numpy
