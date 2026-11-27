import numpy as np 
import random
import matplotlib.pyplot as plt

np.random.seed(42)
random.seed(42)

def sample(vec, suma):
    csum = vec[0]
    u = random.uniform(0, 1) * suma
    for i in range(len(vec)-1):
        if u <= csum:
            return i
        csum += vec[i+1]
    return len(vec) - 1

if __name__ == "__main__":
    sample_vec = [1,100,2,30,3,2,4,5,200,10]
    suma = sum(sample_vec)
    n_samples = 1000

    draws = [sample(sample_vec, suma) for _ in range(n_samples)]
    counts = np.bincount(draws, minlength=len(sample_vec))
    empirical_probs = counts / n_samples
    expected_probs = np.array(sample_vec) / suma

    fig, ax = plt.subplots(figsize=(9, 5))
    indices = np.arange(len(sample_vec))
    width = 0.4

    ax.bar(
        indices - width / 2,
        empirical_probs,
        width=width,
        label="Empirical Frequency (1,000 draws)",
    )
    ax.bar(
        indices + width / 2,
        expected_probs,
        width=width,
        label="Expected Probability (weight / suma)",
    )

    ax.set_title("Weighted Sampling Histogram (1,000 Samples)")
    ax.set_xlabel("Index (i)")
    ax.set_ylabel("Proportion / Probability")
    ax.set_xticks(indices)
    ax.set_xticklabels([f"{i}\n(w={w})" for i, w in enumerate(sample_vec)])
    ax.legend()
    ax.grid(axis="y", linestyle="--", alpha=0.4)

    plt.tight_layout()
    plt.show()