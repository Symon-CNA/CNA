# Cálculo Numérico Aplicado (CNA)

**Universidade de Brasília (UnB)**  
**Faculdade de Tecnologia (FT)**  
**Departamento de Engenharia Mecânica**  
**Disciplina:** Cálculo Numérico Aplicado  
**Semestre:** 2026/2  
**Discente:** Symon Souza da Silva

## Sobre o repositório

Este repositório reúne implementações de métodos numéricos desenvolvidas em práticas para casa (PPCs), exercícios de laboratório e avaliações da disciplina. Sua organização foi pensada como uma biblioteca de consulta: a partir do tipo de problema, o índice abaixo indica o método apropriado, o arquivo que contém a implementação e a principal função a ser consultada.

Os algoritmos numéricos foram implementados explicitamente. NumPy e Matplotlib são utilizados para operações básicas, armazenamento de dados e visualização, sem substituir a lógica dos métodos estudados.

## Índice rápido: problema, método e código

### Sistemas lineares e ajuste de curvas

| Situação-problema | Método | Código | Rotina principal | Estado |
|---|---|---|---|---|
| Resolver um sistema linear geral e inverter matrizes | Decomposição LU | [`Inversão_por_LU.ipynb`](SALA/Inversão_por_LU.ipynb) | Substituição progressiva/regressiva e cálculo de inversa | Executável |
| Resolver sistemas tridiagonais de condução 1D | Algoritmo de Thomas | [`PPC_3.ipynb`](PPC%203/PPC_3.ipynb) | `thomas_algorithm()` | PPC concluído |

### Raízes de equações e polinômios

| Situação-problema | Método | Código | Rotina principal | Estado |
|---|---|---|---|---|
| Encontrar raízes reais em intervalos definidos | Bissecção e Falsa Posição | [`Bissecção e Falsa posição.py`](SALA/Bissecção%20e%20Falsa%20posição.py)<br>[`BissecçãoCNA.ipynb`](SALA/BissecçãoCNA.ipynb)<br>[`FalsaPosição.py.ipynb`](SALA/FalsaPosição.py.ipynb) | Laços iterativos de bissecção e falsa posição | Executável |
| Encontrar raízes simples e múltiplas com derivada | Newton-Raphson e Newton Modificado | [`Newton_Modificado.ipynb`](SALA/Newton_Modificado.ipynb) | `newton_modificado()` | Executável |
| Encontrar raízes sem calcular derivadas | Método da Secante | [`Newton_Secante.ipynb`](SALA/Newton_Secante.ipynb) | `secante()` | Executável |
| Aproximação quadrática para raízes | Método de Müller | [`Metodo_de_Miller.ipynb`](SALA/Metodo_de_Miller.ipynb) | `muller()` | Executável |
| Encontrar todas as raízes reais e complexas de um polinômio | Método de Bairstow | [`PPC_2.ipynb`](PPC%202/PPC_2.ipynb) | `bairstow_roots()` | PPC concluído |

### Otimização

| Situação-problema | Método | Código | Rotina principal | Estado |
|---|---|---|---|---|
| Maximizar/minimizar função escalar em um intervalo | Razão Áurea e Interpolação Quadrática | [`Otimização Unidimensional.py`](SALA/Otimização%20Unidimensional.py) | `razao_aurea()` e `interp_quadratica()` | Executável |
| Otimização multidimensional com e sem zigue-zague | Aclive Máximo e Fletcher-Reeves | [`PPC_4.ipynb`](PPC%204/PPC_4.ipynb) | `aclive_maximo()` e `fletcher_reeves()` | PPC concluído |

### Equações diferenciais ordinárias e problemas de contorno

| Situação-problema | Método | Código | Rotina principal | Estado |
|---|---|---|---|---|
| Integrar EDO de primeira ordem (Sedimentação de Esfera) | Runge-Kutta de quarta ordem (RK4) | [`PPC_1.ipynb`](PPC%201/PPC_1.ipynb) | `rk4()` e solução do modelo dinâmico | PPC concluído |

### Equações diferenciais parciais e transferência de calor

| Situação-problema | Método | Código | Rotina principal | Estado |
|---|---|---|---|---|
| Simular condução transiente unidimensional | Diferenças Finitas implícitas + Thomas | [`PPC_3.ipynb`](PPC%203/PPC_3.ipynb) | `solve_heat_1d()` | PPC concluído |

## Práticas para casa

| Diretório | Situação-problema | Métodos principais | Arquivo principal |
|---|---|---|---|
| [`PPC 1`](PPC%201/) | Sedimentação de uma esfera em baixo Reynolds | RK4 e validação analítica | [`PPC_1.ipynb`](PPC%201/PPC_1.ipynb) |
| [`PPC 2`](PPC%202/) | Raízes de polinômios e autovalores | Bairstow | [`PPC_2.ipynb`](PPC%202/PPC_2.ipynb) |
| [`PPC 3`](PPC%203/) | Condução de calor transiente 1D | Diferenças Finitas implícitas e Thomas | [`PPC_3.ipynb`](PPC%203/PPC_3.ipynb) |
| [`PPC 4`](PPC%204/) | Otimização multidimensional | Aclive Máximo, Fletcher-Reeves e Interpolação Quadrática | [`PPC_4.ipynb`](PPC%204/PPC_4.ipynb) |
| [`PPC Surpresa`](PPC%20Surpresa/) | Avaliação e prática especial em sala | Métodos numéricos aplicados | Ficheiros de projeto |
| [`SALA`](SALA/) | Exercícios, protótipos e avaliações | Vários métodos | Ficheiros `.py` e `.ipynb` |

## Topologia do repositório

```text
CNA/
├── README.md                  # Índice geral por problema e por método
├── .gitignore                 # Arquivos ignorados pelo Git
├── SALA/                      # Exercícios, rotinas e scripts desenvolvidos em aula
│   ├── Bissecção e Falsa posição.py
│   ├── BissecçãoCNA.ipynb
│   ├── FalsaPosição.py.ipynb
│   ├── Inversão_por_LU.ipynb
│   ├── Metodo_de_Miller.ipynb
│   ├── Newton_Modificado.ipynb
│   ├── Newton_Secante.ipynb
│   └── Otimização Unidimensional.py
├── PPC 1/                     # Prática Para Casa 1: Sedimentação de Esfera (RK4)
│   └── PPC_1.ipynb
├── PPC 2/                     # Prática Para Casa 2: Método de Bairstow
│   └── PPC_2.ipynb
├── PPC 3/                     # Prática Para Casa 3: Condução Transiente 1D
│   └── PPC_3.ipynb
├── PPC 4/                     # Prática Para Casa 4: Otimização Multidimensional
│   └── PPC_4.ipynb
└── PPC Surpresa/              # Avaliação especial em sala
