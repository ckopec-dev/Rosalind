# Rosalind Problem: Find a Highest-Scoring Fitting Alignment of Two Strings

## Problem Description
Given two strings `v` and `w`, find a fitting alignment that maximizes the score, where the first string must start at position 0 in the alignment, but the second string may end anywhere.

## Solution Approach
We'll use dynamic programming with a modified scoring scheme. The key difference from global alignment is that we only require the first sequence to start at position 0, not necessarily end at the last position.

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX(a,b) ((a) > (b) ? (a) : (b))
#define MAX3(a,b,c) MAX(MAX(a,b),c)

// Scoring parameters
int MATCH = 1;
int MISMATCH = -1;
int GAP = -1;

// Function to get score for alignment
int score(char a, char b) {
    if (a == b) return MATCH;
    else return MISMATCH;
}

// Function to find highest scoring fitting alignment
void fitting_alignment(char *v, char *w, int m, int n, char *align_v, char *align_w) {
    // Create DP table
    int **dp = (int**)malloc((m + 1) * sizeof(int*));
    for (int i = 0; i <= m; i++) {
        dp[i] = (int*)calloc(n + 1, sizeof(int));
    }
    
    // Initialize first row with gap penalties
    for (int j = 0; j <= n; j++) {
        dp[0][j] = j * GAP;
    }
    
    // Fill DP table
    for (int i = 1; i <= m; i++) {
        for (int j = 1; j <= n; j++) {
            int match = dp[i-1][j-1] + score(v[i-1], w[j-1]);
            int delete = dp[i-1][j] + GAP;
            int insert = dp[i][j-1] + GAP;
            
            dp[i][j] = MAX3(match, delete, insert);
        }
    }
    
    // Find maximum score in last row (since we want fitting alignment)
    int max_score = dp[m][0];
    int max_pos = 0;
    for (int j = 1; j <= n; j++) {
        if (dp[m][j] > max_score) {
            max_score = dp[m][j];
            max_pos = j;
        }
    }
    
    // Backtrack to construct alignment
    int i = m, j = max_pos;
    int align_len = 0;
    
    while (i > 0 && j > 0) {
        int current = dp[i][j];
        int match = dp[i-1][j-1] + score(v[i-1], w[j-1]);
        int delete = dp[i-1][j] + GAP;
        int insert = dp[i][j-1] + GAP;
        
        if (current == match) {
            align_v[align_len] = v[i-1];
            align_w[align_len] = w[j-1];
            i--;
            j--;
        } else if (current == delete) {
            align_v[align_len] = v[i-1];
            align_w[align_len] = '-';
            i--;
        } else {
            align_v[align_len] = '-';
            align_w[align_len] = w[j-1];
            j--;
        }
        align_len++;
    }
    
    // Add remaining characters
    while (i > 0) {
        align_v[align_len] = v[i-1];
        align_w[align_len] = '-';
        i--;
        align_len++;
    }
    
    while (j > 0) {
        align_v[align_len] = '-';
        align_w[align_len] = w[j-1];
        j--;
        align_len++;
    }
    
    // Reverse the alignment strings
    for (int k = 0; k < align_len/2; k++) {
        char temp_v = align_v[k];
        char temp_w = align_w[k];
        align_v[k] = align_v[align_len-1-k];
        align_w[k] = align_w[align_len-1-k];
        align_v[align_len-1-k] = temp_v;
        align_w[align_len-1-k] = temp_w;
    }
    
    // Print result
    printf("%d\n", max_score);
    
    // Free memory
    for (int i = 0; i <= m; i++) {
        free(dp[i]);
    }
    free(dp);
}

int main() {
    char v[1000], w[1000];
    
    // Read input strings
    scanf("%s", v);
    scanf("%s", w);
    
    int m = strlen(v);
    int n = strlen(w);
    
    // Allocate memory for alignment strings
    char *align_v = (char*)malloc((m + n + 1) * sizeof(char));
    char *align_w = (char*)malloc((m + n + 1) * sizeof(char));
    
    fitting_alignment(v, w, m, n, align_v, align_w);
    
    printf("%s\n%s\n", align_v, align_w);
    
    free(align_v);
    free(align_w);
    
    return 0;
}
```

## Explanation

This solution implements a fitting alignment algorithm with the following steps:

1. **Dynamic Programming Table**: Create an m×n DP table where dp[i][j] represents the maximum score for aligning prefix v[0:i] with prefix w[0:j].

2. **Initialization**: Initialize the first row with gap penalties since we're allowing gaps at the beginning of the second string.

3. **Filling the Table**: For each cell, compute the maximum score from three possible operations:
   - Match/Mismatch: dp[i-1][j-1] + score(v[i-1], w[j-1])
   - Deletion: dp[i-1][j] + GAP
   - Insertion: dp[i][j-1] + GAP

4. **Finding Maximum Score**: Since we want a fitting alignment, the maximum score is found in the last row (dp[m][j]) where the first sequence is fully aligned.

5. **Backtracking**: Trace back from the maximum position to construct the actual alignment strings.

## Time and Space Complexity
- **Time Complexity**: O(m×n) where m and n are the lengths of the two strings
- **Space Complexity**: O(m×n) for the DP table

The algorithm correctly handles the fitting alignment requirement where the first string must start at position 0 in the alignment, but the second string can end anywhere.