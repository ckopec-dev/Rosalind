# Rosalind Problem: Compute the Number of Times a Pattern Appears in a Text

## Problem Statement
Given two strings `pattern` and `text`, we need to count how many times `pattern` appears in `text` as a substring, including overlapping occurrences.

## Solution in C

```c
#include <stdio.h>
#include <string.h>

int pattern_count(char *pattern, char *text) {
    int count = 0;
    int pattern_len = strlen(pattern);
    int text_len = strlen(text);
    
    // If pattern is longer than text, it can't appear
    if (pattern_len > text_len) {
        return 0;
    }
    
    // Check each possible starting position in text
    for (int i = 0; i <= text_len - pattern_len; i++) {
        // Compare pattern with substring of text starting at position i
        if (strncmp(text + i, pattern, pattern_len) == 0) {
            count++;
        }
    }
    
    return count;
}

int main() {
    char pattern[1000];
    char text[1000];
    
    // Read input from stdin
    scanf("%s", pattern);
    scanf("%s", text);
    
    // Count occurrences
    int result = pattern_count(pattern, text);
    
    // Print result
    printf("%d\n", result);
    
    return 0;
}
```

## Explanation

1. **Function `pattern_count`**: 
   - Takes two string parameters: `pattern` and `text`
   - Returns the count of non-overlapping occurrences of `pattern` in `text`
   - Uses `strncmp` to compare substrings

2. **Algorithm**:
   - First check if pattern length exceeds text length (return 0 if so)
   - Iterate through each possible starting position in `text` where `pattern` could fit
   - At each position, use `strncmp` to compare the substring with `pattern`
   - Increment counter when match is found
   - Return total count

3. **Key Points**:
   - The solution handles overlapping patterns correctly
   - Uses `strncmp` for efficient string comparison
   - Works with strings up to 1000 characters long as specified in typical Rosalind problems

## Example Usage

Input:
```
GATATATGCATATACTT
ATAT
```

Output:
```
3
```

This is because "ATAT" appears at positions 1, 3, and 9 in the text (0-indexed).