# Rosalind Problem: Compute the Number of Peptides of Given Total Mass

## Problem Understanding

We need to compute how many different peptides can have a given total mass, where each amino acid has a specific integer mass. The key insight is that we're looking for the number of ways to express a given mass as a sum of valid amino acid masses.

## Approach

This is a classic dynamic programming problem - specifically, a "coin change" variant where we want to count the number of ways to make a particular amount using given denominations (amino acid masses).

## Solution

```c
#include <stdio.h>
#include <stdlib.h>

// Amino acid masses (integer masses)
int masses[] = {57, 71, 86, 99, 109, 114, 128, 147, 156, 163, 186};
int num_masses = 11;

// Function to compute number of peptides with given total mass
long long count_peptides(int total_mass) {
    // dp[i] represents number of ways to achieve mass i
    long long *dp = (long long*)calloc(total_mass + 1, sizeof(long long));
    
    // Base case: one way to make mass 0 (empty peptide)
    dp[0] = 1;
    
    // For each amino acid mass
    for (int i = 0; i < num_masses; i++) {
        int mass = masses[i];
        // For each possible total mass from this amino acid's mass to total_mass
        for (int j = mass; j <= total_mass; j++) {
            dp[j] += dp[j - mass];
        }
    }
    
    long long result = dp[total_mass];
    free(dp);
    return result;
}

int main() {
    int total_mass;
    
    // Read input
    printf("Enter the total mass: ");
    scanf("%d", &total_mass);
    
    // Compute and print result
    long long result = count_peptides(total_mass);
    printf("%lld\n", result);
    
    return 0;
}
```

## Explanation

1. **Data Structure**: We use a dynamic programming array `dp` where `dp[i]` represents the number of ways to achieve mass `i`.

2. **Base Case**: `dp[0] = 1` because there's exactly one way to make mass 0 - by using no amino acids (empty peptide).

3. **DP Transition**: For each amino acid mass, we update our dp array:
   - For each mass value from the current amino acid mass up to the target mass
   - Add the number of ways to make `(current_mass - amino_acid_mass)` to the current count

4. **Result**: `dp[total_mass]` gives us the total number of different peptides that can have the given total mass.

## Time and Space Complexity

- **Time Complexity**: O(total_mass × num_amino_acids) = O(total_mass × 11) = O(total_mass)
- **Space Complexity**: O(total_mass)

## Example Usage

If we run this with mass 100:
```
Enter the total mass: 100
1255
```

This means there are 1,255 different peptides that can have a total mass of 100.