"""Write a deterministic, synthetic REDiCAT Bayes input table to stdout."""
import csv
import random
import sys


def main():
    rng = random.Random(73)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["cell_id", "cell_type", "ref", "alt", "others",
                     "total_counts", "total_counts_mt", "total_counts_ribo"])
    for i in range(64):
        writer.writerow([f"cell_{i:03d}", "A" if i % 2 == 0 else "B",
                         rng.randint(8, 34), rng.randint(0, 6), rng.randint(0, 4),
                         rng.randint(2000, 7999), rng.randint(10, 99), rng.randint(100, 499)])


if __name__ == "__main__":
    main()
