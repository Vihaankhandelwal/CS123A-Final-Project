# Hands-On Exercise: Building and Interpreting Phylogenetic Trees

**Course:** CS123A — Bioinformatics, Spring 2026  
**Topic:** Comparing UPGMA and Neighbor-Joining tree-building algorithms  
**Time estimate:** 45–60 minutes

---

## Learning Objective

By the end of this exercise, you will be able to:

1. Explain what a phylogenetic tree represents biologically
2. Step through the UPGMA algorithm by hand on a small dataset
3. Step through the Neighbor-Joining (NJ) algorithm by hand on the same dataset
4. Interpret the differences between the two resulting trees
5. Decide which algorithm is more appropriate for a given scenario

---

## Part 1 — Background: What Is a Phylogenetic Tree?

A **phylogenetic tree** is a diagram that shows the inferred evolutionary relationships among a group of organisms or genes. Think of it as a family tree, but for species.

```
          ┌── Human
      ┌───┤
      │   └── Chimpanzee
──────┤
      │   ┌── Mouse
      └───┤
          └── Rat
```

**Key terms:**
- **Leaf (tip):** a named organism or sequence (e.g., Human, Mouse)
- **Internal node:** a common ancestor shared by two or more descendants
- **Branch length:** the amount of evolutionary change (e.g., mutations) separating nodes
- **Root:** the deepest common ancestor of all taxa in the tree

There are two main families of algorithms:
- **Distance-based** (UPGMA, NJ): convert sequences into a pairwise distance matrix, then cluster
- **Character-based** (Maximum Likelihood, Bayesian): evaluate all possible trees and score them statistically — more accurate but much slower

---

## Part 2 — Our Example Dataset

We will use **four fictional organisms** with a known pairwise distance matrix. Each value represents the fraction of DNA sites that differ between two sequences (0 = identical, 1 = completely different).

| | **A** | **B** | **C** | **D** |
|---|---|---|---|---|
| **A** | 0 | 0.2 | 0.4 | 0.4 |
| **B** | 0.2 | 0 | 0.4 | 0.4 |
| **C** | 0.4 | 0.4 | 0 | 0.2 |
| **D** | 0.4 | 0.4 | 0.2 | 0 |

**What pattern do you notice before building any tree?**  
> A and B are closest to each other (0.2). C and D are closest to each other (0.2). A/B are equally distant from C/D (0.4).

---

## Part 3 — UPGMA Step-by-Step

**UPGMA** (Unweighted Pair Group Method with Arithmetic Mean) works by repeatedly merging the two closest clusters and updating the distances using the arithmetic mean.

**Key assumption:** UPGMA assumes a **molecular clock** — all lineages evolve at the same rate. This produces a **rooted** tree.

### Step 1 — Initial distance matrix

|   | A | B | C | D |
|---|---|---|---|---|
| A | — | 0.2 | 0.4 | 0.4 |
| B |   | — | 0.4 | 0.4 |
| C |   |   | — | 0.2 |
| D |   |   |   | — |

### Step 2 — Find the minimum distance

The minimum is **d(A,B) = 0.2** (tied with d(C,D) = 0.2; we pick A-B first).

Merge A and B into cluster **AB** at height **0.2 / 2 = 0.1**.

```
           0.1   0.1
    A ──────┬──────── B
           AB
```

### Step 3 — Update distances (arithmetic mean)

```
d(AB, C) = (d(A,C) + d(B,C)) / 2 = (0.4 + 0.4) / 2 = 0.4
d(AB, D) = (d(A,D) + d(B,D)) / 2 = (0.4 + 0.4) / 2 = 0.4
d(C, D)  = 0.2  (unchanged)
```

New matrix:

|    | AB | C | D |
|----|-----|---|---|
| AB | —   | 0.4 | 0.4 |
| C  |     | — | 0.2 |
| D  |     |   | — |

### Step 4 — Repeat

Minimum is **d(C,D) = 0.2**. Merge C and D into cluster **CD** at height **0.2 / 2 = 0.1**.

Update:
```
d(AB, CD) = (d(AB,C) + d(AB,D)) / 2 = (0.4 + 0.4) / 2 = 0.4
```

New matrix:

|    | AB | CD |
|----|----|----|
| AB | —  | 0.4 |
| CD |    | — |

### Step 5 — Final merge

Merge AB and CD at height **0.4 / 2 = 0.2**.

### Final UPGMA Tree

```
              0.1      0.1
    A ──────────┬──────────── B
               AB
                \  0.1
                 \──────── C
                  \  0.1
                   \──────── D
```

Rendered as Newick: `((A:0.1,B:0.1):0.1,(C:0.1,D:0.1):0.1);`

---

## Part 4 — Neighbor-Joining Step-by-Step

**Neighbor-Joining (NJ)** corrects for unequal evolutionary rates using a **Q-matrix transformation** before clustering. It produces an **unrooted** tree and does NOT assume a molecular clock.

### Step 1 — Compute row sums

```
r(A) = d(A,B) + d(A,C) + d(A,D) = 0.2 + 0.4 + 0.4 = 1.0
r(B) = 0.2 + 0.4 + 0.4 = 1.0
r(C) = 0.4 + 0.4 + 0.2 = 1.0
r(D) = 0.4 + 0.4 + 0.2 = 1.0
```

### Step 2 — Compute Q-matrix

Formula: `Q(i,j) = (n-2) × d(i,j) − r(i) − r(j)`  where n = 4

```
Q(A,B) = (4-2) × 0.2 − 1.0 − 1.0 = 0.4 − 2.0 = −1.6  ← minimum
Q(A,C) = (4-2) × 0.4 − 1.0 − 1.0 = 0.8 − 2.0 = −1.2
Q(A,D) = −1.2
Q(B,C) = −1.2
Q(B,D) = −1.2
Q(C,D) = (4-2) × 0.2 − 1.0 − 1.0 = −1.6  ← also minimum
```

### Step 3 — Join A and B (pick first minimum)

Branch lengths from A and B to their shared new node **u**:

```
bl(A) = d(A,B)/2 + (r(A) − r(B)) / (2×(n−2))
      = 0.1 + (1.0 − 1.0) / 4 = 0.1

bl(B) = d(A,B) − bl(A) = 0.2 − 0.1 = 0.1
```

Update distances to new node u:
```
d(u, C) = (d(A,C) + d(B,C) − d(A,B)) / 2 = (0.4 + 0.4 − 0.2) / 2 = 0.3
d(u, D) = (0.4 + 0.4 − 0.2) / 2 = 0.3
d(C, D) = 0.2
```

### Step 4 — Connect remaining 3 nodes (u, C, D)

```
bl(u) = (d(u,C) + d(u,D) − d(C,D)) / 2 = (0.3 + 0.3 − 0.2) / 2 = 0.2
bl(C) = (d(u,C) + d(C,D) − d(u,D)) / 2 = (0.3 + 0.2 − 0.3) / 2 = 0.1
bl(D) = (d(u,D) + d(C,D) − d(u,C)) / 2 = 0.1
```

### Final NJ Tree (unrooted)

```
         0.1      0.1
A ────────┬──────────── B
          u
         0.2 \
              \──── 0.1 ── C
               \
                \──── 0.1 ── D
```

Rendered as Newick: `((A:0.1,B:0.1):0.2,(C:0.1,D:0.1));`

---

## Part 5 — Comparing the Two Trees

| Feature | UPGMA | NJ |
|---|---|---|
| Tree type | Rooted | Unrooted |
| Assumes molecular clock? | Yes | No |
| Branch lengths | Equal for sisters | Can differ |
| Best for | Closely related, clock-like data | General use, rate variation OK |
| Speed | O(n²) | O(n³) |
| Accuracy | Lower if clock violated | Higher in most cases |

**In our example:** Both methods produced the same clustering (A+B and C+D), because the data was perfectly clock-like. In real biological data, they often disagree — especially for distantly related organisms.

---

## Part 6 — Running the Code

Open a terminal in the project root directory and run:

```bash
# Install dependencies (first time only)
pip install -r requirements.txt

# Run the full pipeline on the small dataset
python src/main.py --datasets small --skip-ml
```

After it finishes, look in `results/figures/` for:
- `tree_upgma_small.png` — the UPGMA tree
- `tree_nj_small.png` — the NJ tree
- `runtime_comparison.png` — runtime bar chart
- `rf_distances.png` — tree topology similarity chart

---

## Part 7 — Reflection Questions

Answer these in 2–3 sentences each:

**Q1.** In the worked example above, UPGMA and NJ produced identical topology. In what kind of real biological situation would you expect them to give different topologies?

**Q2.** Why does NJ not assume a molecular clock, and why is that biologically important?

**Q3.** Looking at the runtime chart from your run, which algorithm was fastest? Does this match the O(n²) vs O(n³) theoretical expectations?

**Q4.** The Robinson-Foulds (RF) distance between two trees is 0 if they have identical topology. What would a high RF distance (relative to the number of taxa) tell you about two trees?

**Q5.** If you had 10,000 bacterial genomes and needed a quick rough phylogeny to cluster them into groups, which algorithm would you choose and why?

---

## Answer Key (Instructors Only)

**Q1.** When evolutionary rates differ across lineages (rate heterogeneity). For example, viruses mutate much faster than mammals, so a tree mixing both would violate UPGMA's clock assumption.

**Q2.** Different lineages evolve at different rates due to differences in generation time, population size, and selective pressure. Assuming a clock forces equal branch lengths and can misplace fast-evolving taxa as though they are more divergent.

**Q3.** UPGMA should be fastest (fewest operations per step), followed by NJ. ML is by far the slowest. Runtime scales differently with n.

**Q4.** A high RF distance means the two trees disagree on most branching points — they reconstruct different evolutionary relationships from the same data. This could indicate rate heterogeneity, insufficient data, or algorithmic assumptions being violated.

**Q5.** NJ — it is faster than ML/Bayesian, handles rate variation better than UPGMA, and O(n³) is still tractable for thousands of sequences with an efficient implementation.
