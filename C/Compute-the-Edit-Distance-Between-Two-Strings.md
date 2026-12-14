# Rosalind Problem: Compute the Edit Distance Between Two Strings

## Problem Understanding

The edit distance (also known as Levenshtein distance) between two strings is the minimum number of single-character edits (insertions, deletions, or substitutions) required to change one string into another.

## Solution Approach

I'll use dynamic programming to solve this problem. The approach is to build a matrix where `dp[i][j]` represents the edit distance between the first `i` characters of the first string and the first `j` characters of the second string.

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int min(int a, int b, int c) {
    int min_val = a;
    if (b < min_val) min_val = b;
    if (c < min_val) min_val = c;
    return min_val;
}

int edit_distance(char *str1, char *str2) {
    int m = strlen(str1);
    int n = strlen(str2);
    
    // Create a 2D array for dynamic programming
    int **dp = (int**)malloc((m + 1) * sizeof(int*));
    for (int i = 0; i <= m; i++) {
        dp[i] = (int*)malloc((n + 1) * sizeof(int));
    }
    
    // Initialize base cases
    // If first string is empty, we need j insertions
    for (int j = 0; j <= n; j++) {
        dp[0][j] = j;
    }
    
    // If second string is empty, we need i deletions
    for (int i = 0; i <= m; i++) {
        dp[i][0] = i;
    }
    
    // Fill the dp table
    for (int i = 1; i <= m; i++) {
        for (int j = 1; j <= n; j++) {
            if (str1[i-1] == str2[j-1]) {
                // Characters match, no operation needed
                dp[i][j] = dp[i-1][j-1];
            } else {
                // Take minimum of three operations: insertion, deletion, substitution
                dp[i][j] = 1 + min(dp[i-1][j],     // deletion
                                   dp[i][j-1],     // insertion
                                   dp[i-1][j-1]);  // substitution
            }
        }
    }
    
    int result = dp[m][n];
    
    // Free allocated memory
    for (int i = 0; i <= m; i++) {
        free(dp[i]);
    }
    free(dp);
    
    return result;
}

int main() {
    char str1[1000], str2[1000];
    
    printf("Enter first string: ");
    scanf("%s", str1);
    printf("Enter second string: ");
    scanf("%s", str2);
    
    int distance = edit_distance(str1, str2);
    printf("Edit distance: %d\n", distance);
    
    return 0;
}
```

## How it Works

1. **Dynamic Programming Table**: Create a 2D table `dp` where `dp[i][j]` represents the minimum edit distance between the first `i` characters of `str1` and the first `j` characters of `str2`.

2. **Base Cases**:
   - If one string is empty, the edit distance equals the length of the other string (all insertions or deletions)

3. **Recurrence Relation**:
   - If characters match: `dp[i][j] = dp[i-1][j-1]`
   - If characters don't match: `dp[i][j] = 1 + min(dp[i-1][j], dp[i][j-1], dp[i-1][j-1])`
     - `dp[i-1][j]`: deletion
     - `dp[i][j-1]`: insertion  
     - `dp[i-1][j-1]`: substitution

4. **Result**: The bottom-right cell `dp[m][n]` contains the final answer.

## Example

For strings "AGTACG" and "ACACTGG":
```
    ""  A  C  A  C  T  G  G
""   0  1  2  3  4  5  6  7
A    1  1  2  2  3  4  5  6
G    2  2  2  3  3  4  4  5
T    3  3  3  4  4  3  5  6
A    4  4  4  3  4  4  6  7
C    5  5  5  4  3  5  7  8
G    6  6  6  5  4  4  6  7
```

The edit distance is 4.

## Time and Space Complexity

- **Time Complexity**: O(m × n) where m and n are the lengths of the two strings
- **Space Complexity**: O(m × n) for the dynamic programming table