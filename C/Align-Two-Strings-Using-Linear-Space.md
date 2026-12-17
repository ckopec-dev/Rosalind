```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_LEN 1000

// Global variables for the alignment
char str1[MAX_LEN], str2[MAX_LEN];
int score[MAX_LEN][MAX_LEN];
int backtrack[MAX_LEN][MAX_LEN];

// Scoring parameters
const int MATCH = 2;
const int MISMATCH = -1;
const int GAP = -1;

// Function to compute the maximum of three integers
int max3(int a, int b, int c) {
    int max = a;
    if (b > max) max = b;
    if (c > max) max = c;
    return max;
}

// Function to compute the score matrix using linear space
void compute_score_matrix() {
    int m = strlen(str1);
    int n = strlen(str2);
    
    // Initialize first row and column
    for (int i = 0; i <= m; i++) {
        score[i][0] = i * GAP;
    }
    for (int j = 0; j <= n; j++) {
        score[0][j] = j * GAP;
    }
    
    // Fill the score matrix
    for (int i = 1; i <= m; i++) {
        for (int j = 1; j <= n; j++) {
            int match_score = (str1[i-1] == str2[j-1]) ? MATCH : MISMATCH;
            score[i][j] = max3(
                score[i-1][j] + GAP,      // deletion
                score[i][j-1] + GAP,      // insertion
                score[i-1][j-1] + match_score  // match/mismatch
            );
        }
    }
}

// Function to trace back and get alignment
void traceback(int i, int j, char *align1, char *align2, int *len1, int *len2) {
    if (i == 0 && j == 0) {
        return;
    }
    
    if (i > 0 && j > 0) {
        int match_score = (str1[i-1] == str2[j-1]) ? MATCH : MISMATCH;
        if (score[i][j] == score[i-1][j-1] + match_score) {
            traceback(i-1, j-1, align1, align2, len1, len2);
            align1[(*len1)++] = str1[i-1];
            align2[(*len2)++] = str2[j-1];
            return;
        }
    }
    
    if (i > 0 && score[i][j] == score[i-1][j] + GAP) {
        traceback(i-1, j, align1, align2, len1, len2);
        align1[(*len1)++] = str1[i-1];
        align2[(*len2)++] = '-';
        return;
    }
    
    if (j > 0 && score[i][j] == score[i][j-1] + GAP) {
        traceback(i, j-1, align1, align2, len1, len2);
        align1[(*len1)++] = '-';
        align2[(*len2)++] = str2[j-1];
        return;
    }
}

// Function to reverse a string
void reverse_string(char *str, int len) {
    for (int i = 0; i < len/2; i++) {
        char temp = str[i];
        str[i] = str[len-1-i];
        str[len-1-i] = temp;
    }
}

int main() {
    // Read input strings
    scanf("%s", str1);
    scanf("%s", str2);
    
    int m = strlen(str1);
    int n = strlen(str2);
    
    // Compute the score matrix
    compute_score_matrix();
    
    // Get the alignment
    char align1[MAX_LEN], align2[MAX_LEN];
    int len1 = 0, len2 = 0;
    
    traceback(m, n, align1, align2, &len1, &len2);
    
    // Reverse the strings to get correct order
    reverse_string(align1, len1);
    reverse_string(align2, len2);
    
    // Print results
    printf("%d\n", score[m][n]);
    printf("%s\n", align1);
    printf("%s\n", align2);
    
    return 0;
}
```