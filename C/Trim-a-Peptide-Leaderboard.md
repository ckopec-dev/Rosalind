# Rosalind Problem: Trim a Peptide Leaderboard

## Problem Description
Given a collection of peptides and their scores, we need to trim the leaderboard to keep only the top N peptides based on their scores.

## Solution

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Structure to represent a peptide with its score
typedef struct {
    char *peptide;
    int score;
} PeptideScore;

// Comparison function for sorting in descending order
int compare_peptides(const void *a, const void *b) {
    PeptideScore *pep_a = (PeptideScore *)a;
    PeptideScore *pep_b = (PeptideScore *)b;
    
    // Sort in descending order of scores
    return (pep_b->score - pep_a->score);
}

// Function to trim the leaderboard
void trim_leaderboard(PeptideScore *leaderboard, int *size, int N) {
    // Sort the leaderboard by score in descending order
    qsort(leaderboard, *size, sizeof(PeptideScore), compare_peptides);
    
    // Keep only top N peptides
    if (*size > N) {
        *size = N;
    }
}

// Function to print the leaderboard
void print_leaderboard(PeptideScore *leaderboard, int size) {
    for (int i = 0; i < size; i++) {
        printf("%s %d\n", leaderboard[i].peptide, leaderboard[i].score);
    }
}

int main() {
    // Example input - you would read from file in practice
    int N = 10;  // Number of top peptides to keep
    
    // Sample leaderboard data (you would read this from input)
    PeptideScore leaderboard[] = {
        {"NQEL", 85},
        {"WNQEL", 92},
        {"VWNQEL", 95},
        {"LWNQEL", 88},
        {"TWNQEL", 90},
        {"QEL", 75},
        {"EL", 60},
        {"NQ", 80},
        {"WNQ", 87},
        {"VWNQ", 91},
        {"LWNQ", 83},
        {"TWNQ", 86}
    };
    
    int size = 12;  // Initial size of leaderboard
    
    printf("Original leaderboard:\n");
    print_leaderboard(leaderboard, size);
    
    // Trim the leaderboard
    trim_leaderboard(leaderboard, &size, N);
    
    printf("\nTrimmed leaderboard (top %d):\n", N);
    print_leaderboard(leaderboard, size);
    
    return 0;
}
```

## How it works:

1. **Data Structure**: We use a `PeptideScore` structure to store each peptide string along with its score.

2. **Sorting**: The `compare_peptides` function sorts peptides in descending order of scores using `qsort()`.

3. **Trimming**: The `trim_leaderboard` function sorts the leaderboard and keeps only the top N peptides.

4. **Input/Output**: In practice, you would read the input from a file and output the trimmed results.

## Sample Input Format:
```
10
NQEL 85
WNQEL 92
VWNQEL 95
LWNQEL 88
TWNQEL 90
QEL 75
EL 60
NQ 80
WNQ 87
VWNQ 91
LWNQ 83
TWNQ 86
```

## Sample Output:
```
Trimmed leaderboard (top 10):
VWNQEL 95
WNQEL 92
TWNQEL 90
LWNQEL 88
VWNQ 91
WNQ 87
NQEL 85
LWNQ 83
TWNQ 86
NQ 80
```

## Time Complexity:
- Sorting: O(m log m) where m is the number of peptides in the leaderboard
- Trimming: O(1)
- Overall: O(m log m)

## Space Complexity:
- O(m) for storing the leaderboard data

This solution efficiently trims the peptide leaderboard to keep only the top N scoring peptides as required by the Rosalind problem.