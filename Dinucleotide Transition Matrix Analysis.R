
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

if (!requireNamespace("Biostrings", quietly = TRUE)) {
  BiocManager::install("Biostrings")
}

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2")
}

if (!requireNamespace("tidyr", quietly = TRUE)) {
  install.packages("tidyr")
}


library(Biostrings)
library(ggplot2)
library(tidyr)


file_path <- "C:/Users/bodla/Downloads/course-code-repo-main/course-code-repo-main/bioinformatics_(BIOL130-230)/genomics_gene-parsing-processing/YeastGenes/YAL001C.txt"

seq_lines <- suppressWarnings(readLines(file_path))

seq_lines <- seq_lines[!grepl("^>", seq_lines)]

sequence <- toupper(
  paste(seq_lines, collapse = "")
)

sequence <- gsub("[^ATGC]", "", sequence)

cat("Sequence Length:", nchar(sequence), "bp\n")


bases <- c("A","T","G","C")

transition_matrix <- matrix(
  0,
  nrow = 4,
  ncol = 4,
  dimnames = list(bases,bases)
)

for(i in 1:(nchar(sequence)-1)){
  
  first_base <- substr(sequence,i,i)
  
  second_base <- substr(sequence,i+1,i+1)
  
  transition_matrix[first_base,second_base] <-
    transition_matrix[first_base,second_base] + 1
}


transition_probabilities <-
  sweep(
    transition_matrix,
    1,
    rowSums(transition_matrix),
    "/"
  )

print(round(transition_probabilities,3))


write.csv(
  transition_probabilities,
  "dinucleotide_transition_matrix.csv"
)

heatmap_data <- as.data.frame(transition_probabilities)

heatmap_data$From_Base <- rownames(heatmap_data)

heatmap_data <- pivot_longer(
  heatmap_data,
  cols = c(A, T, G, C),
  names_to = "To_Base",
  values_to = "Probability"
)

colnames(heatmap_data) <- c(
  "From_Base",
  "To_Base",
  "Probability"
)

p <- ggplot(
  heatmap_data,
  aes(
    x = To_Base,
    y = From_Base,
    fill = Probability
  )
) +
  geom_tile(color = "white") +
  geom_text(
    aes(
      label = round(Probability,3)
    ),
    color = "black",
    size = 5
  ) +
  scale_fill_gradient(
    low = "white",
    high = "steelblue"
  ) +
  labs(
    title = "Dinucleotide Transition Probability Matrix",
    x = "Next Nucleotide",
    y = "Current Nucleotide",
    fill = "Probability"
  ) +
  theme_minimal(base_size = 14)

print(p)

ggsave(
  "dinucleotide_transition_heatmap.png",
  width = 8,
  height = 6,
  dpi = 300
)



max_transition <- which(
  transition_matrix == max(transition_matrix),
  arr.ind = TRUE
)

cat("\nMost Frequent Transition:\n")

cat(
  rownames(transition_matrix)[max_transition[1]],
  "→",
  colnames(transition_matrix)[max_transition[2]],
  "\n"
)