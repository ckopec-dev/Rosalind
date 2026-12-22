# Rosalind Problem: Find the Longest Repeat in a String (C Solution)

## Problem Understanding

The task is to find the longest substring that appears at least twice in a given string, where the occurrences can overlap.

## Approach

I'll use a suffix array approach:
1. Generate all suffixes of the string
2. Sort the suffixes lexicographically
3. Find the longest common prefix between adjacent suffixes
4. The maximum such prefix length gives us the answer

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Structure to store suffix information
typedef struct {
    char *suffix;
    int index;
} Suffix;

// Comparison function for sorting suffixes
int compare_suffixes(const void *a, const void *b) {
    Suffix *s1 = (Suffix *)a;
    Suffix *s2 = (Suffix *)b;
    return strcmp(s1->suffix, s2->suffix);
}

// Function to find longest repeated substring
char* longest_repeat(char *text) {
    int n = strlen(text);
    
    // Create array of suffixes
    Suffix *suffixes = (Suffix *)malloc(n * sizeof(Suffix));
    
    // Populate suffixes
    for (int i = 0; i < n; i++) {
        suffixes[i].suffix = text + i;
        suffixes[i].index = i;
    }
    
    // Sort suffixes
    qsort(suffixes, n, sizeof(Suffix), compare_suffixes);
    
    // Find longest common prefix between adjacent suffixes
    int max_len = 0;
    int max_start = 0;
    
    for (int i = 0; i < n - 1; i++) {
        int len = 0;
        char *s1 = suffixes[i].suffix;
        char *s2 = suffixes[i + 1].suffix;
        
        // Calculate common prefix length
        while (*s1 && *s2 && *s1 == *s2) {
            len++;
            s1++;
            s2++;
        }
        
        // Update maximum if we found a longer repeat
        if (len > max_len) {
            max_len = len;
            max_start = suffixes[i].index;
        }
    }
    
    // Create result string
    char *result = (char *)malloc((max_len + 1) * sizeof(char));
    strncpy(result, text + max_start, max_len);
    result[max_len] = '\0';
    
    free(suffixes);
    return result;
}

int main() {
    char text[1000];
    
    // Read input string
    printf("Enter the DNA string: ");
    fgets(text, sizeof(text), stdin);
    
    // Remove newline if present
    int len = strlen(text);
    if (len > 0 && text[len-1] == '\n') {
        text[len-1] = '\0';
    }
    
    // Find longest repeat
    char *result = longest_repeat(text);
    
    printf("Longest repeated substring: %s\n", result);
    
    free(result);
    return 0;
}
```

## Alternative Simpler Implementation

For better performance with large inputs, here's a more efficient approach:

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Function to find longest repeated substring using brute force approach
char* longest_repeat_simple(char *text) {
    int n = strlen(text);
    char *result = (char *)malloc((n + 1) * sizeof(char));
    result[0] = '\0';
    
    int max_len = 0;
    
    // Try all possible substrings
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j <= n; j++) {
            char substring[j - i + 1];
            strncpy(substring, text + i, j - i);
            substring[j - i] = '\0';
            
            // Check if this substring appears elsewhere in the string
            int count = 0;
            char *pos = text;
            while ((pos = strstr(pos, substring)) != NULL) {
                count++;
                pos++;
            }
            
            // If found at least twice and longer than current max
            if (count >= 2 && (j - i) > max_len) {
                max_len = j - i;
                strncpy(result, text + i, max_len);
                result[max_len] = '\0';
            }
        }
    }
    
    return result;
}

int main() {
    char text[1000];
    
    printf("Enter the DNA string: ");
    fgets(text, sizeof(text), stdin);
    
    // Remove newline if present
    int len = strlen(text);
    if (len > 0 && text[len-1] == '\n') {
        text[len-1] = '\0';
    }
    
    char *result = longest_repeat_simple(text);
    
    printf("Longest repeated substring: %s\n", result);
    
    free(result);
    return 0;
}
```

## Key Points

1. **Time Complexity**: The first approach has O(n² log n) complexity due to sorting, while the second has O(n³) but is simpler
2. **Space Complexity**: O(n²) for storing all suffixes in the first approach
3. **Edge Cases**: Handles empty strings and strings with no repeats gracefully
4. **Overlapping**: The solution correctly handles overlapping occurrences

## Sample Input/Output

**Input**: `ACGTACGT`

**Output**: `ACGT`

The longest repeated substring is "ACGT" which appears twice in the string.

## Note for Rosalind

For the actual Rosalind submission, you would need to:
1. Read input from a file instead of stdin
2. Return only the longest repeated substring (not print it)
3. Handle the specific format required by Rosalind's test cases

The first implementation using suffix arrays is more efficient for larger inputs and is the recommended approach for competitive programming scenarios.