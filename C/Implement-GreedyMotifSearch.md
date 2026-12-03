# Rosalind Problem: Implement_GreedyMotifSearch

## Problem Description
Implement the greedy motif search algorithm to find the best motif in a set of DNA sequences.

## Solution in C

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAX_N 1000
#define MAX_K 20
#define ALPHABET_SIZE 4

// DNA nucleotides: A=0, C=1, G=2, T=3
char nucleotides[] = {'A', 'C', 'G', 'T'};

// Convert nucleotide to index
int nucleotide_to_index(char c) {
    switch (c) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default: return -1;
    }
}

// Convert index to nucleotide
char index_to_nucleotide(int i) {
    return nucleotides[i];
}

// Calculate score of a motif matrix
int calculate_score(char motifs[][MAX_K], int k, int t) {
    int score = 0;
    int count[ALPHABET_SIZE][MAX_K] = {0};
    
    // Count nucleotides at each position
    for (int i = 0; i < t; i++) {
        for (int j = 0; j < k; j++) {
            int index = nucleotide_to_index(motifs[i][j]);
            count[index][j]++;
        }
    }
    
    // Calculate score
    for (int j = 0; j < k; j++) {
        int max_count = 0;
        for (int i = 0; i < ALPHABET_SIZE; i++) {
            if (count[i][j] > max_count) {
                max_count = count[i][j];
            }
        }
        score += (t - max_count);
    }
    
    return score;
}

// Get consensus string from motif matrix
void get_consensus(char motifs[][MAX_K], int k, int t, char* consensus) {
    int count[ALPHABET_SIZE][MAX_K] = {0};
    
    // Count nucleotides at each position
    for (int i = 0; i < t; i++) {
        for (int j = 0; j < k; j++) {
            int index = nucleotide_to_index(motifs[i][j]);
            count[index][j]++;
        }
    }
    
    // Build consensus string
    for (int j = 0; j < k; j++) {
        int max_count = 0;
        int max_index = 0;
        for (int i = 0; i < ALPHABET_SIZE; i++) {
            if (count[i][j] > max_count) {
                max_count = count[i][j];
                max_index = i;
            }
        }
        consensus[j] = index_to_nucleotide(max_index);
    }
    consensus[k] = '\0';
}

// Get the profile matrix
void get_profile(char motifs[][MAX_K], int k, int t, double profile[ALPHABET_SIZE][MAX_K]) {
    // Initialize profile matrix
    for (int i = 0; i < ALPHABET_SIZE; i++) {
        for (int j = 0; j < k; j++) {
            profile[i][j] = 0.0;
        }
    }
    
    // Count nucleotides at each position
    int count[ALPHABET_SIZE][MAX_K] = {0};
    for (int i = 0; i < t; i++) {
        for (int j = 0; j < k; j++) {
            int index = nucleotide_to_index(motifs[i][j]);
            count[index][j]++;
        }
    }
    
    // Convert counts to probabilities
    for (int j = 0; j < k; j++) {
        for (int i = 0; i < ALPHABET_SIZE; i++) {
            profile[i][j] = (double)count[i][j] / t;
        }
    }
}

// Calculate probability of a k-mer given profile
double calculate_probability(char kmer[], int k, double profile[ALPHABET_SIZE][MAX_K]) {
    double prob = 1.0;
    for (int i = 0; i < k; i++) {
        int index = nucleotide_to_index(kmer[i]);
        prob *= profile[index][i];
    }
    return prob;
}

// Find the best motif in a sequence given the profile
void find_best_motif(char* sequence, int n, int k, double profile[ALPHABET_SIZE][MAX_K], char* best_motif) {
    double max_prob = -1.0;
    double prob;
    
    for (int i = 0; i <= n - k; i++) {
        char kmer[MAX_K + 1];
        strncpy(kmer, sequence + i, k);
        kmer[k] = '\0';
        
        prob = calculate_probability(kmer, k, profile);
        if (prob > max_prob) {
            max_prob = prob;
            strcpy(best_motif, kmer);
        }
    }
}

// Greedy motif search implementation
void greedy_motif_search(char sequences[][MAX_N], int n, int k, int t, char* best_motifs) {
    // Initialize best motifs with first k-mers from each sequence
    for (int i = 0; i < t; i++) {
        for (int j = 0; j < k; j++) {
            best_motifs[i * MAX_K + j] = sequences[i][j];
        }
        best_motifs[i * MAX_K + k] = '\0';
    }
    
    // Store current motifs
    char current_motifs[MAX_K][MAX_K];
    char temp_motifs[MAX_K][MAX_K];
    
    // Copy initial motifs
    for (int i = 0; i < t; i++) {
        strcpy(current_motifs[i], best_motifs + i * MAX_K);
    }
    
    // Try all possible k-mers in first sequence as the first motif
    for (int i = 0; i <= n - k; i++) {
        // Initialize with current k-mer from first sequence
        strcpy(temp_motifs[0], sequences[0] + i);
        
        // Find best motifs for remaining sequences
        for (int j = 1; j < t; j++) {
            double profile[ALPHABET_SIZE][MAX_K];
            get_profile(temp_motifs, k, j, profile);
            
            char best_kmer[MAX_K + 1];
            find_best_motif(sequences[j], n, k, profile, best_kmer);
            strcpy(temp_motifs[j], best_kmer);
        }
        
        // Check if this is better than current best
        int current_score = calculate_score(current_motifs, k, t);
        int temp_score = calculate_score(temp_motifs, k, t);
        
        if (temp_score < current_score) {
            for (int l = 0; l < t; l++) {
                strcpy(current_motifs[l], temp_motifs[l]);
            }
        }
    }
    
    // Copy result back
    for (int i = 0; i < t; i++) {
        strcpy(best_motifs + i * MAX_K, current_motifs[i]);
    }
}

// Main function to solve the problem
int main() {
    int k, t;
    char sequences[MAX_K][MAX_N];
    
    // Read input
    scanf("%d %d", &k, &t);
    
    for (int i = 0; i < t; i++) {
        scanf("%s", sequences[i]);
    }
    
    // Initialize result
    char best_motifs[MAX_K * MAX_K];
    
    // Run greedy motif search
    greedy_motif_search(sequences, strlen(sequences[0]), k, t, best_motifs);
    
    // Output result
    for (int i = 0; i < t; i++) {
        printf("%s\n", best_motifs + i * MAX_K);
    }
    
    return 0;
}
```

## Explanation

This C implementation of GreedyMotifSearch works as follows:

1. **Data Structures**: 
   - Uses arrays to represent DNA sequences and motifs
   - Implements nucleotide conversion between characters and indices

2. **Key Functions**:
   - `nucleotide_to_index()` and `index_to_nucleotide()`: Convert between nucleotides and indices
   - `calculate_score()`: Computes the score of a motif matrix (number of mismatches from consensus)
   - `get_profile()`: Calculates the profile matrix (probability of each nucleotide at each position)
   - `find_best_motif()`: Finds the best k-mer in a sequence given a profile
   - `greedy_motif_search()`: Implements the core greedy algorithm

3. **Algorithm Steps**:
   - For each possible k-mer in the first sequence, use it as the initial motif
   - Build a profile matrix from the current set of motifs
   - Find the best k-mer in each remaining sequence according to this profile
   - Continue until all sequences are processed
   - Keep track of the best overall solution

4. **Time Complexity**: O(t * n * k * t * n) where t is number of sequences and n is sequence length

The algorithm uses a greedy approach that tries different starting positions and builds motifs iteratively, selecting the best motifs at each step to minimize the total score.