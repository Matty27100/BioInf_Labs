import math
import matplotlib.pyplot as plt

S1 = "AGCTAAGATC"         # "+" model
S2 = "CGCTACAACTGGTAC"    # "-" model
T = "CATGCTAATCCGTACTGTAACACG"
letters = ["A", "C", "G", "T"]
window = 15
pseudocount = 0.001


def transitions(seq):
    # T[i][j] = count(ij) / count(i as a first letter of a pair)
    counts = {a: {b: 0 for b in letters} for a in letters}
    for a, b in zip(seq, seq[1:]):
        counts[a][b] += 1
    return {a: {b: counts[a][b] / max(sum(counts[a].values()), 1) for b in letters} for a in letters}


def show(title, matrix):
    print(title)
    print("    " + "".join(f"{b:>8}" for b in letters))
    for a in letters:
        print(f"{a:<4}" + "".join(f"{matrix[a][b]:>8.2f}" for b in letters))
    print()


plus = transitions(S1)
minus = transitions(S2)
llm = {a: {b: math.log2((plus[a][b] + pseudocount) / (minus[a][b] + pseudocount)) for b in letters} for a in letters}

show("S1 (+) transitions", plus)
show("S2 (-) transitions", minus)
show("LLM = log2(P+ / P-)", llm)

scores = []
for start in range(len(T) - window + 1):
    w = T[start:start + window]
    score = sum(llm[a][b] for a, b in zip(w, w[1:]))
    scores.append(score)
    print(f"W{start + 1} = {w}: {score:.2f}")

plt.plot(range(1, len(scores) + 1), scores, marker="o")
plt.axhline(0, color="gray")
plt.xlabel("window")
plt.ylabel("score")
plt.show()
