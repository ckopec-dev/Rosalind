# Finding a Highest-Scoring Local Alignment of Two Strings

I'll solve this Rosalind problem step by step, implementing the Smith-Waterman algorithm for local sequence alignment.

## Problem Understanding

We need to find the highest-scoring local alignment between two strings using the Smith-Waterman algorithm with a given scoring matrix and gap penalty.

## Solution Approach

1. Implement the Smith-Waterman dynamic programming algorithm
2. Use the provided scoring matrix (BLOSUM62)
3. Handle gap penalties correctly
4. Trace back to find the optimal local alignment

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAX_LEN 1000
#define GAP_PENALTY -5

// BLOSUM62 scoring matrix (simplified version)
int blosum62[26][26] = {
    // A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V  B  Z  X  *
    {4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, -2, -1, 0, -4}, // A
    {-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, -1, 0, -1, -4}, // R
    {-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, -1, -1, -3, -2, -3, 3, 0, -1, -4}, // N
    {-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, -1, -1, -3, -2, -3, 4, 1, -1, -4}, // D
    {0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -1, -4}, // C
    {-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, 0, 3, -1, -4}, // Q
    {-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1, -4}, // E
    {0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, -2, -2, -1, -4}, // G
    {-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, 0, 0, -1, -4}, // H
    {-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, -3, -3, -1, -4}, // I
    {-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, -4, -3, -1, -4}, // L
    {-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, 0, 1, -1, -4}, // K
    {-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, -3, -1, -1, -4}, // M
    {-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, -3, -3, -1, -4}, // F
    {-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, -2, -1, -1, -4}, // P
    {1, -1, -1, -1, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, 0, -1, -1, -1, -4}, // S
    {0, -1, -1, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -3, -2, 0, -1, -1, -1, -4}, // T
    {-3, -3, -3, -3, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -3, 9, 2, -3, -3, -3, -1, -4}, // W
    {-2, -2, -2, -2, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 6, -1, -2, -1, -1, -4}, // Y
    {0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, 0, 0, -3, -1, 4, -3, -2, -1, -4}, // V
    {-2, -1, 3, 4, -3, 0, 1, -2, 0, -3, -4, 0, -3, -3, -2, -1, -1, -3, -2, -3, 4, 1, -1, -4}, // B
    {-1, 0, 0, 1, -3, 3, 4, -2, 0, -3, -3, 1, -1, -3, -1, -1, -1, -3, -1, -2, 1, 5, -1, -4}, // Z
    {0, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -4}, // X
    {-4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, 1}  // *
};

// Get BLOSUM62 score for two amino acids
int get_score(char a, char b) {
    if (a == 'X' || b == 'X') return 0;
    
    int idx_a = (a >= 'A' && a <= 'Z') ? a - 'A' : 23; // X is at index 23
    int idx_b = (b >= 'A' && b <= 'Z') ? b - 'A' : 23;
    
    return blosum62[idx_a][idx_b];
}

// Smith-Waterman algorithm for local alignment
void smith_waterman(char *seq1, char *seq2, int len1, int len2, 
                   char *align1, char *align2, int *max_score) {
    
    // Create DP table
    int **dp = (int**)malloc((len1 + 1) * sizeof(int*));
    for (int i = 0; i <= len1; i++) {
        dp[i] = (int*)calloc(len2 + 1, sizeof(int));
    }
    
    // Fill the DP table
    int max_score_val = 0;
    int max_i = 0, max_j = 0;
    
    for (int i = 1; i <= len1; i++) {
        for (int j = 1; j <= len2; j++) {
            int match = dp[i-1][j-1] + get_score(seq1[i-1], seq2[j-1]);
            int delete = dp[i-1][j] + GAP_PENALTY;
            int insert = dp[i][j-1] + GAP_PENALTY;
            dp[i][j] = fmax(0, fmax(match, fmax(delete, insert)));
            
            if (dp[i][j] > max_score_val) {
                max_score_val = dp[i][j];
                max_i = i;
                max_j = j;
            }
        }
    }
    
    *max_score = max_score_val;
    
    // Trace back to build alignment
    int idx1 = max_i, idx2 = max_j;
    int align_len = 0;
    
    while (idx1 > 0 && idx2 > 0 && dp[idx1][idx2] > 0) {
        int current = dp[idx1][idx2];
        int diagonal = dp[idx1-1][idx2-1];
        int up = dp[idx1-1][idx2];
        int left = dp[idx1][idx2-1];
        
        if (current == diagonal + get_score(seq1[idx1-1], seq2[idx2-1])) {
            // Match/mismatch
            align1[align_len] = seq1[idx1-1];
            align2[align_len] = seq2[idx2-1];
            idx1--;
            idx2--;
        } else if (current == up + GAP_PENALTY) {
            // Deletion in sequence 2
            align1[align_len] = seq1[idx1-1];
            align2[align_len] = '-';
            idx1--;
        } else {
            // Insertion in sequence 2
            align1[align_len] = '-';
            align2[align_len] = seq2[idx2-1];
            idx2--;
        }
        align_len++;
    }
    
    // Reverse the alignments (since we built them backwards)
    for (int i = 0; i < align_len/2; i++) {
        char temp1 = align1[i];
        char temp2 = align2[i];
        align1[i] = align1[align_len-1-i];
        align2[i] = align2[align_len-1-i];
        align1[align_len-1-i] = temp1;
        align2[align_len-1-i] = temp2;
    }
    
    // Clean up
    for (int i = 0; i <= len1; i++) {
        free(dp[i]);
    }
    free(dp);
}

int main() {
    char seq1[MAX_LEN], seq2[MAX_LEN];
    
    // Read input sequences
    fgets(seq1, MAX_LEN, stdin);
    seq1[strcspn(seq1, "\n")] = 0;  // Remove newline
    
    fgets(seq2, MAX_LEN, stdin);
    seq2[strcspn(seq2, "\n")] = 0;
    
    int len1 = strlen(seq1);
    int len2 = strlen(seq2);
    
    char align1[MAX_LEN], align2[MAX_LEN];
    int max_score;
    
    // Run Smith-Waterman algorithm
    smith_waterman(seq1, seq2, len1, len2, align1, align2, &max_score);
    
    // Output results
    printf("%d\n", max_score);
    printf("%s\n", align1);
    printf("%s\n", align2);
    
    return 0;
}
```

## How It Works

1. **BLOSUM62 Matrix**: The scoring matrix is pre-defined for amino acid comparisons.

2. **Dynamic Programming Table**: 
   - We create a DP table where `dp[i][j]` represents the maximum score ending at positions i-1 and j-1 in the sequences.
   - Each cell is computed as the maximum of:
     - Match/mismatch score from diagonal: `dp[i-1][j-1] + score(seq1[i-1], seq2[j-1])`
     - Deletion penalty: `dp[i-1][j] + gap_penalty`
     - Insertion penalty: `dp[i][j-1] + gap_penalty`
   - The value is capped at 0 to ensure local alignment.

3. **Traceback**: 
   - Start from the cell with maximum score
   - Follow the path that led to that score back to a zero cell
   - Build the alignment string during traceback

4. **Output**: 
   - First line: maximum score
   - Second line: first sequence with gaps
   - Third line: second sequence with gaps

## Time and Space Complexity

- **Time Complexity**: O(m×n) where m and n are the lengths of the sequences
- **Space Complexity**: O(m×n) for the DP table

This implementation handles local alignment properly by allowing alignments to start anywhere in the sequences, which is the key difference from global alignment algorithms.