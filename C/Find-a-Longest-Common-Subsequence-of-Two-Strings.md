# Rosalind Problem: Find a Longest Common Subsequence of Two Strings (C Solution)

## Problem Understanding

We need to find the longest common subsequence (LCS) between two strings using dynamic programming.

## Solution Approach

I'll use a 2D dynamic programming table where `dp[i][j]` represents the length of LCS for the first `i` characters of string1 and first `j` characters of string2.

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_LEN 1000

int max(int a, int b) {
    return (a > b) ? a : b;
}

char* longestCommonSubsequence(char* s1, char* s2) {
    int m = strlen(s1);
    int n = strlen(s2);
    
    // Create DP table
    int dp[MAX_LEN][MAX_LEN];
    
    // Initialize base cases
    for (int i = 0; i <= m; i++) {
        dp[i][0] = 0;
    }
    for (int j = 0; j <= n; j++) {
        dp[0][j] = 0;
    }
    
    // Fill the DP table
    for (int i = 1; i <= m; i++) {
        for (int j = 1; j <= n; j++) {
            if (s1[i-1] == s2[j-1]) {
                dp[i][j] = dp[i-1][j-1] + 1;
            } else {
                dp[i][j] = max(dp[i-1][j], dp[i][j-1]);
            }
        }
    }
    
    // Backtrack to find the actual LCS
    int len = dp[m][n];
    char* result = (char*)malloc(len + 1);
    result[len] = '\0';
    
    int i = m, j = n;
    int pos = len - 1;
    
    while (i > 0 && j > 0) {
        if (s1[i-1] == s2[j-1]) {
            result[pos--] = s1[i-1];
            i--;
            j--;
        } else if (dp[i-1][j] > dp[i][j-1]) {
            i--;
        } else {
            j--;
        }
    }
    
    return result;
}

int main() {
    char s1[MAX_LEN], s2[MAX_LEN];
    
    // Read input strings
    printf("Enter first string: ");
    fgets(s1, MAX_LEN, stdin);
    s1[strcspn(s1, "\n")] = '\0';  // Remove newline
    
    printf("Enter second string: ");
    fgets(s2, MAX_LEN, stdin);
    s2[strcspn(s2, "\n")] = '\0';  // Remove newline
    
    // Find and print the LCS
    char* lcs = longestCommonSubsequence(s1, s2);
    printf("Longest Common Subsequence: %s\n", lcs);
    
    free(lcs);
    return 0;
}
```

## Alternative Input Method (for Rosalind format)

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_LEN 1000

int max(int a, int b) {
    return (a > b) ? a : b;
}

char* longestCommonSubsequence(char* s1, char* s2) {
    int m = strlen(s1);
    int n = strlen(s2);
    
    // Create DP table
    int dp[MAX_LEN][MAX_LEN];
    
    // Initialize base cases
    for (int i = 0; i <= m; i++) {
        dp[i][0] = 0;
    }
    for (int j = 0; j <= n; j++) {
        dp[0][j] = 0;
    }
    
    // Fill the DP table
    for (int i = 1; i <= m; i++) {
        for (int j = 1; j <= n; j++) {
            if (s1[i-1] == s2[j-1]) {
                dp[i][j] = dp[i-1][j-1] + 1;
            } else {
                dp[i][j] = max(dp[i-1][j], dp[i][j-1]);
            }
        }
    }
    
    // Backtrack to find the actual LCS
    int len = dp[m][n];
    char* result = (char*)malloc(len + 1);
    result[len] = '\0';
    
    int i = m, j = n;
    int pos = len - 1;
    
    while (i > 0 && j > 0) {
        if (s1[i-1] == s2[j-1]) {
            result[pos--] = s1[i-1];
            i--;
            j--;
        } else if (dp[i-1][j] > dp[i][j-1]) {
            i--;
        } else {
            j--;
        }
    }
    
    return result;
}

int main() {
    char s1[MAX_LEN], s2[MAX_LEN];
    
    // Read input from stdin (as expected by Rosalind)
    fgets(s1, MAX_LEN, stdin);
    s1[strcspn(s1, "\n")] = '\0';
    fgets(s2, MAX_LEN, stdin);
    s2[strcspn(s2, "\n")] = '\0';
    
    // Find and print the LCS
    char* lcs = longestCommonSubsequence(s1, s2);
    printf("%s\n", lcs);
    
    free(lcs);
    return 0;
}
```

## How it works:

1. **Dynamic Programming Table**: Create a 2D table `dp[i][j]` where each cell represents the length of LCS for substrings `s1[0:i]` and `s2[0:j]`

2. **Fill DP Table**: 
   - If characters match: `dp[i][j] = dp[i-1][j-1] + 1`
   - If they don't match: `dp[i][j] = max(dp[i-1][j], dp[i][j-1])`

3. **Backtrack**: Reconstruct the actual LCS by following the path from `dp[m][n]` back to `dp[0][0]`

## Time and Space Complexity:
- **Time Complexity**: O(m×n) where m and n are lengths of the strings
- **Space Complexity**: O(m×n) for the DP table

## Example:
For input strings "AACCTTGG" and "ACACTGTGA":
- The LCS would be "AACTTG"
- Length would be 6

This solution efficiently finds the longest common subsequence using dynamic programming principles.