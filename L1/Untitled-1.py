from collections import Counter
import matplotlib.pyplot as plt

S = "abcgbacgbagcbagabcgb"


def combination_frequency(sequence, length):
    combinations = []

    for i in range(len(sequence) - length + 1):
        combination = sequence[i:i + length]
        combinations.append(combination)

    frequency = Counter(combinations)

    return frequency.most_common()


def create_chart(frequencies, title):
    combinations = []
    counts = []

    for combination, count in frequencies:
        combinations.append(combination)
        counts.append(count)

    plt.figure(figsize=(10, 5))
    plt.bar(combinations, counts)

    plt.title(title)
    plt.xlabel("Combination")
    plt.ylabel("Frequency")



frequency_2 = combination_frequency(S, 2)

print("2-letter combinations:")

for combination, count in frequency_2:
    print(combination, ":", count)

create_chart(
    frequency_2,
    "Frequency of 2-letter combinations"
)



frequency_3 = combination_frequency(S, 3)

print("\n3-letter combinations:")

for combination, count in frequency_3:
    print(combination, ":", count)

create_chart(
    frequency_3,
    "Frequency of 3-letter combinations"
)


plt.show()