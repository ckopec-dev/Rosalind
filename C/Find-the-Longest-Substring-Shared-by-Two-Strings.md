# Find the Longest Substring Shared by Two Strings - C Solution

Here's a solution to the Rosalind problem "Find the Longest Substring Shared by Two Strings" using C:

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Function to find the longest common substring
char* longest_common_substring(char* s1, char* s2) {
    int len1 = strlen(s1);
    int len2 = strlen(s2);
    
    // Create a 2D array to store lengths of common substrings
    int** dp = (int**)malloc((len1 + 1) * sizeof(int*));
    for (int i = 0; i <= len1; i++) {
        dp[i] = (int*)calloc(len2 + 1, sizeof(int));
    }
    
    int max_length = 0;
    int ending_pos_s1 = 0; // ending position in s1
    
    // Fill the dp table
    for (int i = 1; i <= len1; i++) {
        for (int j = 1; j <= len2; j++) {
            if (s1[i-1] == s2[j-1]) {
                dp[i][j] = dp[i-1][j-1] + 1;
                if (dp[i][j] > max_length) {
                    max_length = dp[i][j];
                    ending_pos_s1 = i;
                }
            } else {
                dp[i][j] = 0;
            }
        }
    }
    
    // Extract the longest common substring
    if (max_length == 0) {
        char* result = (char*)malloc(1);
        result[0] = '\0';
        return result;
    }
    
    char* result = (char*)malloc(max_length + 1);
    int start_pos = ending_pos_s1 - max_length;
    strncpy(result, s1 + start_pos, max_length);
    result[max_length] = '\0';
    
    // Free memory
    for (int i = 0; i <= len1; i++) {
        free(dp[i]);
    }
    free(dp);
    
    return result;
}

int main() {
    char s1[1000], s2[1000];
    
    // Read input strings
    printf("Enter first string: ");
    fgets(s1, sizeof(s1), stdin);
    s1[strcspn(s1, "\n")] = '\0';  // Remove newline
    
    printf("Enter second string: ");
    fgets(s2, sizeof(s2), stdin);
    s2[strcspn(s2, "\n")] = '\0';  // Remove newline
    
    // Find longest common substring
    char* result = longest_common_substring(s1, s2);
    
    // Print result
    printf("Longest common substring: %s\n", result);
    
    free(result);
    return 0;
}
```

## How the Algorithm Works

This solution uses dynamic programming to find the longest common substring:

1. **DP Table Creation**: Create a 2D array `dp` where `dp[i][j]` represents the length of the common substring ending at position `i-1` in string `s1` and position `j-1` in string `s2`.

2. **Fill DP Table**:
   - If characters match: `dp[i][j] = dp[i-1][j-1] + 1`
   - If characters don't match: `dp[i][j] = 0`

3. **Track Maximum**: Keep track of the maximum length found and the ending position in the first string.

4. **Extract Result**: Use the ending position and maximum length to extract the actual substring.

## Time and Space Complexity

- **Time Complexity**: O(m × n) where m and n are the lengths of the two strings
- **Space Complexity**: O(m × n) for the DP table

## Sample Input/Output

```
Enter first string: ABABC
Enter second string: BABCA
Longest common substring: BABC
```

## Alternative Implementation (More Memory Efficient)

If you're dealing with very large strings and want to optimize space:

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

char* longest_common_substring_optimized(char* s1, char* s2) {
    int len1 = strlen(s1);
    int len2 = strlen(s2);
    
    // Use only two rows instead of full matrix
    int* prev = (int*)calloc(len2 + 1, sizeof(int));
    int* curr = (int*)calloc(len2 + 1, sizeof(int));
    
    int max_length = 0;
    int ending_pos_s1 = 0;
    
    for (int i = 1; i <= len1; i++) {
        for (int j = 1; j <= len2; j++) {
            if (s1[i-1] == s2[j-1]) {
                curr[j] = prev[j-1] + 1;
                if (curr[j] > max_length) {
                    max_length = curr[j];
                    ending_pos_s1 = i;
                }
            } else {
                curr[j] = 0;
            }
        }
        // Swap arrays
        int* temp = prev;
        prev = curr;
        curr = temp;
    }
    
    if (max_length == 0) {
        char* result = (char*)malloc(1);
        result[0] = '\0';
        free(prev);
        free(curr);
        return result;
    }
    
    char* result = (char*)malloc(max_length + 1);
    int start_pos = ending_pos_s1 - max_length;
    strncpy(result, s1 + start_pos, max_length);
    result[max_length] = '\0';
    
    free(prev);
    free(curr);
    return result;
}
```

This optimized version uses O(n) space instead of O(m×n), which is more memory efficient for large inputs.