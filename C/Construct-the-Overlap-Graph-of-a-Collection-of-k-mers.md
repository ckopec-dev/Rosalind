```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_KMER_LEN 1000
#define MAX_KMERS 10000

// Structure to store k-mer information
typedef struct {
    char kmer[MAX_KMER_LEN];
    int len;
} KMer;

// Function to get the suffix of a k-mer (k-1 characters)
char* get_suffix(char* kmer, int k) {
    static char suffix[MAX_KMER_LEN];
    strncpy(suffix, kmer + 1, k - 1);
    suffix[k - 1] = '\0';
    return suffix;
}

// Function to get the prefix of a k-mer (k-1 characters)
char* get_prefix(char* kmer, int k) {
    static char prefix[MAX_KMER_LEN];
    strncpy(prefix, kmer, k - 1);
    prefix[k - 1] = '\0';
    return prefix;
}

int main() {
    KMer kmers[MAX_KMERS];
    int num_kmers = 0;
    int k = 0;
    
    // Read input from stdin
    char line[MAX_KMER_LEN];
    while (fgets(line, sizeof(line), stdin)) {
        // Remove newline character
        line[strcspn(line, "\n")] = 0;
        
        if (strlen(line) == 0) continue;
        
        strcpy(kmers[num_kmers].kmer, line);
        kmers[num_kmers].len = strlen(line);
        
        if (k == 0) {
            k = kmers[num_kmers].len;
        }
        
        num_kmers++;
    }
    
    // For each k-mer, check if it overlaps with others
    for (int i = 0; i < num_kmers; i++) {
        char* suffix = get_suffix(kmers[i].kmer, k);
        
        for (int j = 0; j < num_kmers; j++) {
            if (i == j) continue;
            
            char* prefix = get_prefix(kmers[j].kmer, k);
            
            // Check if suffix of kmer[i] matches prefix of kmer[j]
            if (strcmp(suffix, prefix) == 0) {
                printf("%s %s\n", kmers[i].kmer, kmers[j].kmer);
            }
        }
    }
    
    return 0;
}
```

This C solution solves the Rosalind problem "Construct the Overlap Graph of a Collection of k-mers":

1. **Input Reading**: Reads k-mers from standard input until EOF
2. **Data Structure**: Uses a `KMer` structure to store each k-mer and its length
3. **Overlap Detection**: For each k-mer, it:
   - Extracts the suffix (all characters except the first)
   - Checks against all other k-mers' prefixes (all characters except the last)
   - If they match, prints the pair in the required format

4. **Output Format**: Prints pairs of k-mers where the first k-mer's suffix overlaps with the second k-mer's prefix

The algorithm has O(n²) time complexity where n is the number of k-mers, which is acceptable for the problem constraints. The solution handles the specific requirements of the Rosalind problem by outputting all directed edges in the overlap graph where a k-mer overlaps with another k-mer.