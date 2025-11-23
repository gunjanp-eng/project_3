#!/usr/bin/env python3
import pandas as pd
import matplotlib.pyplot as plt
from collections import defaultdict


# ============================================================
#  PART 1: READ input.txt & GENERATE MATRIX FILES
# ============================================================

matrix = defaultdict(lambda: defaultdict(int))
offsets = set()
frag_lengths = set()

# ---- Read from input.txt ----
with open("input.txt", "r") as f:
    for line in f:
        if not line.strip():
            continue
        parts = line.strip().split()
        if len(parts) != 3:
            continue

        offset = int(parts[0])
        flen = int(parts[1])
        count = int(parts[2])

        matrix[flen][offset] = count
        offsets.add(offset)
        frag_lengths.add(flen)

offsets = sorted(offsets)
frag_lengths = sorted(frag_lengths)

# ---- Wide Format ----
with open("wide_matrix.tsv", "w") as f:
    f.write("fragment_length\t" + "\t".join(map(str, offsets)) + "\n")
    for flen in frag_lengths:
        row = [str(matrix[flen].get(off, 0)) for off in offsets]
        f.write(str(flen) + "\t" + "\t".join(row) + "\n")

# ---- Long Format ----
with open("long_matrix.tsv", "w") as f:
    for flen in frag_lengths:
        for off in offsets:
            f.write(f"{off}\t{flen}\t{matrix[flen].get(off,0)}\n")

print("Generated:")
print("  wide_matrix.tsv")
print("  long_matrix.tsv")


# ============================================================
#  PART 2: V-PLOT FROM WIDE MATRIX
# ============================================================

print("Generating V-plot from Wide Matrix...")

df_wide = pd.read_csv("wide_matrix.tsv", sep="\t")
df_wide = df_wide.set_index("fragment_length")

plt.figure(figsize=(14, 10))

plt.imshow(
    df_wide,
    aspect="auto",
    origin="lower",
    extent=[
        df_wide.columns.astype(int).min(),
        df_wide.columns.astype(int).max(),
        df_wide.index.min(),
        df_wide.index.max()
    ]
)

plt.colorbar(label="Count")
plt.title("cfDNA V-Plot (Wide Matrix)")
plt.xlabel("Offset (bp)")
plt.ylabel("Fragment Length (bp)")
plt.axvline(0, color="white", linestyle="--", linewidth=1)

plt.savefig("v_plot_wide.png", dpi=300)
plt.close()

print("Saved: v_plot_wide.png")


# ============================================================
#  PART 3: V-PLOT FROM LONG MATRIX
# ============================================================

print("Generating V-plot from Long Matrix...")

df_long = pd.read_csv("long_matrix.tsv", sep="\t", names=["offset","fragment_length","count"])
pivot = df_long.pivot(index="fragment_length", columns="offset", values="count").fillna(0)

plt.figure(figsize=(14, 10))

plt.imshow(
    pivot,
    aspect="auto",
    origin="lower",
    extent=[
        pivot.columns.min(), pivot.columns.max(),
        pivot.index.min(), pivot.index.max()
    ]
)

plt.colorbar(label="Count")
plt.title("cfDNA V-Plot (Long Matrix)")
plt.xlabel("Offset (bp)")
plt.ylabel("Fragment Length (bp)")
plt.axvline(0, color="white", linestyle="--", linewidth=1)

plt.savefig("v_plot_long.png", dpi=300)
plt.close()

print("Saved: v_plot_long.png")
