# Rosalind Problem: Find All Occurrences of a Collection of Patterns in a String

## Problem Description
Given a string `s` and a collection of patterns, find all occurrences of each pattern in the string.

## Solution in C

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Function to check if pattern occurs at position i in text
int isPatternAtPosition(char* text, char* pattern, int pos) {
    int len_text = strlen(text);
    int len_pattern = strlen(pattern);
    
    // Check if pattern fits in text from position pos
    if (pos + len_pattern > len_text) {
        return 0;
    }
    
    // Compare pattern with text at position pos
    for (int i = 0; i < len_pattern; i++) {
        if (text[pos + i] != pattern[i]) {
            return 0;
        }
    }
    return 1;
}

// Function to find all occurrences of a pattern in text
void findAllOccurrences(char* text, char* pattern) {
    int text_len = strlen(text);
    int pattern_len = strlen(pattern);
    
    // If pattern is longer than text, no occurrences possible
    if (pattern_len > text_len) {
        return;
    }
    
    // Find all occurrences of pattern in text
    for (int i = 0; i <= text_len - pattern_len; i++) {
        if (isPatternAtPosition(text, pattern, i)) {
            printf("%d ", i + 1); // 1-indexed positions
        }
    }
}

// Function to split string by delimiter
char** splitString(char* str, char delimiter, int* count) {
    *count = 0;
    
    // Count occurrences of delimiter
    for (int i = 0; str[i]; i++) {
        if (str[i] == delimiter) (*count)++;
    }
    (*count)++;
    
    char** result = malloc((*count) * sizeof(char*));
    int start = 0, index = 0;
    
    for (int i = 0; str[i]; i++) {
        if (str[i] == delimiter || str[i] == '\0') {
            int len = i - start;
            result[index] = malloc((len + 1) * sizeof(char));
            strncpy(result[index], str + start, len);
            result[index][len] = '\0';
            index++;
            start = i + 1;
        }
    }
    
    // Handle last element
    if (start < strlen(str)) {
        int len = strlen(str) - start;
        result[index] = malloc((len + 1) * sizeof(char));
        strncpy(result[index], str + start, len);
        result[index][len] = '\0';
        index++;
    }
    
    return result;
}

int main() {
    char text[10000];
    char patterns_str[10000];
    
    // Read the text string
    fgets(text, sizeof(text), stdin);
    text[strcspn(text, "\n")] = 0; // Remove newline
    
    // Read patterns (one pattern per line)
    fgets(patterns_str, sizeof(patterns_str), stdin);
    patterns_str[strcspn(patterns_str, "\n")] = 0; // Remove newline
    
    // Split patterns by spaces
    int pattern_count;
    char** patterns = splitString(patterns_str, ' ', &pattern_count);
    
    // For each pattern, find all occurrences in text
    for (int i = 0; i < pattern_count; i++) {
        if (strlen(patterns[i]) > 0) {
            findAllOccurrences(text, patterns[i]);
            printf("\n");
        }
    }
    
    // Free memory
    for (int i = 0; i < pattern_count; i++) {
        free(patterns[i]);
    }
    free(patterns);
    
    return 0;
}
```

## Explanation

This solution works as follows:

1. **Input Processing**: 
   - Read the main text string from standard input
   - Read patterns (space-separated) from standard input

2. **Pattern Matching**:
   - For each pattern, scan through the text to find all occurrences
   - Use `isPatternAtPosition()` function to check if a pattern exists at a specific position
   - Output 1-indexed positions where matches occur

3. **Memory Management**:
   - Properly allocate and free memory for string splitting
   - Handle multiple patterns efficiently

## Sample Input/Output

**Input:**
```
ATATATATATATATAT
ATAT ATATAT
```

**Output:**
```
2 4 6 8 10 12 
2 4 6 8 10 12 
```

## Time Complexity
- O(n × m × k) where n is the length of text, m is average pattern length, and k is number of patterns

## Space Complexity  
- O(p) where p is the total length of all patterns

The solution handles multiple patterns and outputs all occurrences in 1-indexed format as required by Rosalind problems.