import math

sequences = ["AGTCTA", "CTCAAG", "TCTAGC", "ACATCC", "GTCAAT"]
letters = ["A", "T", "C", "G"]
length = len(sequences[0])
null_model = 0.25
pseudocount = 1e-26

pfm = {letter: [0] * length for letter in letters}
for seq in sequences:
    for pos, letter in enumerate(seq):
        pfm[letter][pos] += 1

pwm = {
    letter: [max(count, pseudocount) / len(sequences) for count in pfm[letter]]
    for letter in letters
}

llm = {letter: [math.log(p / null_model) for p in pwm[letter]] for letter in letters}


def show(title, matrix, fmt):
    print(title)
    print("    " + "".join(f"{pos:>8}" for pos in range(1, length + 1)))
    for letter in letters:
        print(f"{letter:<4}" + "".join(f"{value:>8{fmt}}" for value in matrix[letter]))
    print()


show("PFM", pfm, "d")
show("PWM", pwm, ".2f")
show("LLM", llm, ".2f")

S = "ACTGCTGACA"

for start in range(len(S) - length + 1):
    window = S[start:start + length]
    values = [llm[letter][pos] for pos, letter in enumerate(window)]
    terms = " + ".join(f"{letter}{pos + 1}({value:.2f})" for pos, (letter, value) in enumerate(zip(window, values)))
    print(f"Sw{start + 1} = {window}: {terms} = {sum(values):.2f}")
