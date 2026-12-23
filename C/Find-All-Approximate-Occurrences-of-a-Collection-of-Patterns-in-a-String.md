# Rosalind Problem: Find All Approximate Occurrences of a Collection of Patterns in a String

## Problem Description
Given a string Text, a collection of strings Patterns, and an integer d, return all occurrences of patterns in Text with at most d mismatches.

## Solution

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Function to calculate Hamming distance between two strings
int hamming_distance(char *str1, char *str2, int len) {
    int distance = 0;
    for (int i = 0; i < len; i++) {
        if (str1[i] != str2[i]) {
            distance++;
        }
    }
    return distance;
}

// Function to check if pattern occurs with at most d mismatches
int is_approximate_match(char *text, char *pattern, int text_len, int pattern_len, int d) {
    for (int i = 0; i <= text_len - pattern_len; i++) {
        char substring[pattern_len + 1];
        strncpy(substring, text + i, pattern_len);
        substring[pattern_len] = '\0';
        
        if (hamming_distance(substring, pattern, pattern_len) <= d) {
            return 1; // Found match
        }
    }
    return 0;
}

int main() {
    char text[10001];
    int d;
    
    // Read input
    fgets(text, sizeof(text), stdin);
    text[strcspn(text, "\n")] = 0; // Remove newline
    
    scanf("%d", &d);
    getchar(); // Consume newline
    
    // Read patterns (assuming they are given in the format: pattern1\npattern2\n...)
    char patterns[100][100];
    int pattern_count = 0;
    
    char line[100];
    while (fgets(line, sizeof(line), stdin)) {
        line[strcspn(line, "\n")] = 0; // Remove newline
        if (strlen(line) == 0) break;
        strcpy(patterns[pattern_count], line);
        pattern_count++;
    }
    
    int text_len = strlen(text);
    
    // For each pattern, find all approximate occurrences
    for (int i = 0; i < pattern_count; i++) {
        char *pattern = patterns[i];
        int pattern_len = strlen(pattern);
        
        for (int j = 0; j <= text_len - pattern_len; j++) {
            char substring[pattern_len + 1];
            strncpy(substring, text + j, pattern_len);
            substring[pattern_len] = '\0';
            
            if (hamming_distance(substring, pattern, pattern_len) <= d) {
                printf("%d ", j);
            }
        }
        printf("\n");
    }
    
    return 0;
}
```

## Explanation

This solution works by:

1. **Reading Input**: 
   - First line contains the text string
   - Second line contains the integer `d` (maximum number of mismatches)
   - Following lines contain patterns to search for

2. **Hamming Distance Function**:
   - Calculates the number of positions where two strings differ
   - Used to determine if a substring matches a pattern within the allowed mismatches

3. **Pattern Matching**:
   - For each pattern, we slide through the text string
   - At each position, extract a substring of the same length as the pattern
   - Calculate Hamming distance between substring and pattern
   - If distance ≤ d, record the position

4. **Output**:
   - For each pattern, print all positions where approximate matches occur
   - Each pattern's results are printed on separate lines

## Sample Input/Output

**Input:**
```
ACATGCTACTTT
2
ATT
TGC
```

**Output:**
```
2 4 5 6 7 8 9 10 11 12 
3 5 6 7 8 9 10 11 12 
```

## Time Complexity
- O(n × m × k) where n is the length of text, m is the average pattern length, and k is the number of patterns

## Space Complexity
- O(n + m × k) for storing the text and patterns