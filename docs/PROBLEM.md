# Codeforces 2291A — Multi-Agent Collaboration Routing
*(ICPC 2026 Online Challenge 2 powered by Huawei)*

- **Time limit per test:** 5 seconds
- **Memory limit per test:** 256 megabytes
- **Judge compiler:** GNU G++17 7.3.0
- **Type:** Optimization problem (any valid execution order is accepted; approximate solutions expected; no proof of optimality required).

## 1. Problem Description
There are $N$ agents, indexed from $1$ to $N$. Each agent $i$ has:
- Capability score $Q_i \in [0, 100]$ (real)
- Output length $O_i \in [0, 50000]$ (integer)
- Input-token price $p_i^{in} \in [1, 10000]$ (integer)
- Output-token price $p_i^{out} \in [1, 10000]$ (integer)

An execution order is a permutation $\pi = (\pi_1, \pi_2, \dots, \pi_N)$, where $\pi_k$ is the agent executed at position $k$, and $pos(i)$ is the unique position of agent $i$ in $\pi$.

For each ordered pair of distinct agents $(i, j)$:
- $S_{i,j} \in [0, 100]$ is the collaboration gain when $j$ executes immediately after $i$ ($S_{i,i} = 0$, directed, not necessarily symmetric).
- $R_{i,j} \in [0, 1]$ is the error-propagation risk when $j$ executes immediately after $i$ ($R_{i,i} = 0$, directed, not necessarily symmetric).
- **Only consecutive pairs $(\pi_k, \pi_{k+1})$ contribute to $S$ and $R$.**

### Evaluation & Hard Constraints
1. **Token propagation:** Original request has $L_0$ tokens. Agent at position $k$ receives:
   $$T_k = L_0 + \sum_{h=1}^{k-1} O_{\pi_h}$$
2. **Token cost:**
   $$Cost_k = p_{\pi_k}^{in} T_k + p_{\pi_k}^{out} O_{\pi_k}, \qquad Cost = \sum_{k=1}^{N} Cost_k$$
3. **Permutation:** Every agent $1 \dots N$ appears exactly once.
4. **Precedence constraints:** For each given directed edge $u \to v$, must satisfy $pos(u) < pos(v)$. (The precedence graph is a DAG with distinct edges.)
5. **Position intervals:** For every agent $i$, must satisfy $l_i \le pos(i) \le r_i$.
6. **Token-cost budget:** Must satisfy $Cost \le B$.

An output violating any constraint receives **0 points**. At least one valid execution order is guaranteed to exist.

## 2. Input & Output Ranges
- $1 \le N \le 500$
- $1 \le L_0 \le 200\,000$
- $1 \le B \le 10^{15}$
- $0 \le M \le 5000$
- Real numbers have 1–3 digits before an optional `.`, and 1–3 digits after `.` if present (no sign, no scientific notation, no NaN/inf).
- Output: exactly $N$ integers $\pi_1, \dots, \pi_N$ separated by ASCII whitespace. Do not print score or extra text.

## 3. Scoring & Contest Evaluation
For a valid permutation $\pi$:
$$Q = \sum_{i=1}^{N} Q_i, \quad G = \sum_{k=1}^{N-1} S_{\pi_k, \pi_{k+1}}, \quad E = \sum_{k=1}^{N-1} R_{\pi_k, \pi_{k+1}}, \quad U = Q + 100(N - 1)$$

- If $U > 0$:
  $$Points = 100 \cdot \frac{Q + G}{U} \cdot e^{-Cost / B} \cdot e^{-0.002 E}$$
- If $U = 0$ (i.e., $N = 1, Q_1 = 0$), the quality factor $\frac{Q+G}{U}$ is defined as $1$.
- Every valid output scores in $[0, 100]$ directly from the instance (not normalized against jury).
- $Cost = B$ gives factor $e^{-1}$ (not zero).
- On $N = 500$, $e^{-0.002 E}$ can drop as low as $e^{-0.002 \cdot 499} \approx e^{-1}$, making risk comparable in scale to gain and cost.
- **Testsets:** 25 preliminary tests, 100 final tests. Each preliminary test has 4 final siblings with the same $N$ and generator family (fresh disjoint seeds). Final tests include controlled families where each of the 3 order-dependent terms ($G$, $Cost$, $E$) matters.
- **Local scorer:** `tools/local_scorer.cpp` (compile: `g++ -O2 -std=c++17 tools/local_scorer.cpp -o tools/local_scorer`, run: `./tools/local_scorer INSTANCE OUTPUT`).

## 4. Official Samples

### Sample 1
Input:
```text
4 10 150
20.0 4 1 2
18.0 2 3 1
25.0 6 2 1
15.0 1 1 1
0 3 15 2
8 0 7 1
4 5 0 12
1 1 1 0
0 0.08 0.04 0.10
0.03 0 0.06 0.09
0.07 0.05 0 0.02
0.10 0.10 0.10 0
2
1 3
3 4
1 3
1 2
2 3
4 4