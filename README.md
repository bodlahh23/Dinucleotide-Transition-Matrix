# Dinucleotide-Transition-Matrix
Developed an R-based bioinformatics workflow to analyze over 10,000 bp of Saccharomyces cerevisiae genomic DNA and quantify dinucleotide transition probabilities. Constructed Markov-style transition matrices to characterize nucleotide sequence structure and generated heatmap visualizations using ggplot2 to identify non-random genomic patterns.
Built using **Biostrings**, **ggplot2**, and statistical sequence analysis methods.

---

# Project Overview

DNA sequences are not arranged randomly. Certain nucleotides are more likely to follow one another due to biological mechanisms such as mutation bias, codon usage preferences, replication processes, and evolutionary selection.

This project analyzes over 10,000 base pairs of *Saccharomyces cerevisiae* genomic DNA to characterize nucleotide transition behavior and identify non-random sequence organization.

The workflow:

- Parses FASTA-formatted yeast genomic sequences
- Extracts dinucleotide transitions across the DNA sequence
- Computes nucleotide-to-nucleotide transition frequencies
- Constructs a 4 × 4 transition matrix
- Converts transition counts into probabilities
- Visualizes transition patterns using a heatmap
- Identifies dominant sequence transitions and nucleotide biases

The project demonstrates fundamental concepts in computational genomics, probability modeling, and biological sequence analysis.

---

# Tools & Technologies

- **R**
- **Biostrings (Bioconductor)** — genomic sequence parsing
- **ggplot2** — data visualization
- **reshape2** — matrix reshaping for visualization
- **Base R** — statistical computation and matrix operations
- **FASTA sequence processing**

---

# Biological Motivation

The probability that one nucleotide follows another provides insight into genome organization and sequence composition.

Dinucleotide transition analysis can reveal:

- Sequence composition biases
- Mutation tendencies
- Evolutionary pressures
- Codon usage patterns
- Local sequence structure

Transition matrices are a foundational tool in sequence analysis and represent the basis of first-order Markov models commonly used in bioinformatics.

---

# Pipeline Workflow

## 1. Sequence Processing

The pipeline reads FASTA-formatted yeast genomic sequences.

### Processing Steps

- Reads genomic sequence files
- Removes FASTA header records (`>Scer`)
- Concatenates sequence lines
- Converts all bases to uppercase
- Removes any non-DNA characters
- Calculates overall sequence length

### Example Input

```text
>Scer
ATGCA
```

### Processed Sequence

```text
ATGCA
```

---

## 2. Dinucleotide Extraction

Adjacent nucleotide pairs are extracted across the sequence.

### Example

DNA sequence:

```text
ATGCA
```

Extracted transitions:

```text
A → T

T → G

G → C

C → A
```

Each transition contributes to the transition matrix.

---

## 3. Transition Matrix Construction

A 4 × 4 matrix is generated that records how frequently each nucleotide transitions to every other nucleotide.

| Current Base | A | T | G | C |
|-------------|---|---|---|---|
| A | Count | Count | Count | Count |
| T | Count | Count | Count | Count |
| G | Count | Count | Count | Count |
| C | Count | Count | Count | Count |

Rows represent the current nucleotide and columns represent the following nucleotide.

---

## 4. Probability Calculation

Raw transition counts are normalized to probabilities.

For each nucleotide:

```r
Transition Probability =
Transition Count / Total Transitions From That Base
```

Each matrix row sums to approximately 1.0.

---

## 5. Heatmap Visualization

Transition probabilities are visualized using a heatmap generated with **ggplot2**.

Features:

- Darker cells represent higher transition probabilities.
- Lighter cells represent lower transition probabilities.
- Numerical probability values are displayed within each cell.
- Allows rapid identification of nucleotide transition biases.

---

# Results

Analysis of the *Saccharomyces cerevisiae* genomic sequence revealed clear non-random nucleotide transition patterns.

### Key Findings

- The most common transition was **A → A**.
- Adenine was frequently observed as the next nucleotide regardless of the starting base.
- Transitions ending in cytosine generally exhibited lower probabilities.
- Transition probabilities were distributed unevenly across nucleotide pairs.
- Results indicate that nucleotide organization within the analyzed genomic region is structured rather than random.

### Most Frequent Transition

```text
A → A
```

Observed transition probability:

```text
0.399
```

This indicates that approximately 39.9% of transitions originating from adenine were followed by another adenine.

---

# Visualization

## Figure 1. Dinucleotide Transition Probability Matrix

![Dinucleotide Transition Heatmap](dinucleotide_transition_heatmap.png)

**Caption:** Heatmap showing dinucleotide transition probabilities calculated from *Saccharomyces cerevisiae* genomic DNA. Rows represent the current nucleotide and columns represent the subsequent nucleotide. Darker shades indicate higher transition probabilities. The strongest transition observed was A→A (0.399), while transitions to cytosine generally occurred at lower frequencies. The unequal distribution of probabilities suggests non-random sequence organization and nucleotide composition bias within the genome.

---

# Output Files

The pipeline generates:

| File | Description |
|--------|------------|
| `dinucleotide_transition_matrix.csv` | Transition probability matrix |
| `dinucleotide_transition_heatmap.png` | Heatmap visualization |
| `dinucleotide_transition_analysis.R` | Analysis script |

---

# Applications

This project demonstrates several key bioinformatics concepts:

- Genome sequence analysis
- Probabilistic sequence modeling
- Transition matrix construction
- Markov chain fundamentals
- Biological pattern discovery
- Statistical interpretation of genomic data
- Scientific data visualization
