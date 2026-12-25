# Rosalind Problem: Mendel's First Law (MEND)

## Problem Description

Given three positive integers k, m, and n representing the number of organisms of each genotype in a population:
- k: homozygous dominant individuals (AA)
- m: heterozygous individuals (Aa)
- n: homozygous recessive individuals (aa)

Return the probability that two randomly selected individuals will produce an offspring with a dominant phenotype.

## Solution

```csharp
using System;

public class MendelsFirstLaw
{
    public static double CalculateProbability(int k, int m, int n)
    {
        // Total number of individuals
        int total = k + m + n;
        
        // Total possible pairs (with replacement)
        double totalPairs = total * (double)total;
        
        // Calculate the probability of getting a dominant phenotype
        // We need to consider all cases where offspring has dominant phenotype
        
        // Case 1: Both parents are homozygous dominant (AA x AA)
        // Probability = 1 (always dominant)
        double aa_aa = k * (double)k;
        
        // Case 2: One parent is homozygous dominant, other is heterozygous (AA x Aa)
        // Probability = 1 (always dominant)
        double aa_aa = k * (double)m * 2; // *2 because order matters (AAxAa and AaxAA)
        
        // Case 3: One parent is homozygous dominant, other is homozygous recessive (AA x aa)
        // Probability = 1 (always dominant)
        double aa_aa_recessive = k * (double)n * 2;
        
        // Case 4: Both parents are heterozygous (Aa x Aa)
        // Probability = 0.75 (3/4 chance of dominant phenotype)
        double a_a = m * (double)m * 0.75;
        
        // Case 5: One parent is heterozygous, other is homozygous recessive (Aa x aa)
        // Probability = 0.5 (1/2 chance of dominant phenotype)
        double a_aa = m * (double)n * 2 * 0.5;
        
        // Case 6: Both parents are homozygous recessive (aa x aa)
        // Probability = 0 (no dominant phenotype possible)
        double aa_aa_recessive_both = n * (double)n;
        
        // Total favorable outcomes
        double favorableOutcomes = aa_aa + aa_aa + aa_aa_recessive + a_a + a_aa;
        
        // Probability = favorable outcomes / total possible pairs
        return favorableOutcomes / totalPairs;
    }
    
    public static void Main()
    {
        // Example usage with sample data
        int k = 2; // homozygous dominant
        int m = 2; // heterozygous
        int n = 2; // homozygous recessive
        
        double result = CalculateProbability(k, m, n);
        Console.WriteLine($"Probability: {result:F5}");
        
        // For the actual Rosalind problem, you would read from input file
        // and output the result in the required format
    }
}
```

## Alternative Implementation (More Efficient)

```csharp
using System;

public class MendelsFirstLawOptimized
{
    public static double CalculateProbability(int k, int m, int n)
    {
        int total = k + m + n;
        
        // Total number of ways to choose 2 individuals from total
        double totalWays = (double)total * (total - 1) / 2;
        
        // Number of ways to get dominant phenotype
        // Case 1: Both parents are AA -> all offspring dominant
        double aa_aa = (double)k * (k - 1) / 2;
        
        // Case 2: One parent is AA, other is Aa or aa -> all offspring dominant
        double aa_aa = k * m;
        double aa_aa_recessive = k * n;
        
        // Case 3: Both parents are Aa -> 3/4 chance of dominant
        double a_a = (double)m * (m - 1) / 2 * 0.75;
        
        // Case 4: One parent is Aa, other is aa -> 1/2 chance of dominant
        double a_aa = m * n * 0.5;
        
        double favorableWays = aa_aa + aa_aa + aa_aa_recessive + a_a + a_aa;
        
        return favorableWays / totalWays;
    }
    
    public static void Main()
    {
        // Read input from file or stdin as needed
        int k = 2; // homozygous dominant
        int m = 2; // heterozygous
        int n = 2; // homozygous recessive
        
        double result = CalculateProbability(k, m, n);
        Console.WriteLine($"{result:F5}");
    }
}
```

## Explanation

The key insight is to calculate the probability that two randomly selected individuals will produce offspring with a dominant phenotype (A_).

**Genotype combinations and their offspring probabilities:**
1. **AA × AA**: All offspring are AA → 100% dominant
2. **AA × Aa**: All offspring are A_ → 100% dominant  
3. **AA × aa**: All offspring are A_ → 100% dominant
4. **Aa × Aa**: 75% AA, 25% aa → 75% dominant
5. **Aa × aa**: 50% A_, 50% aa → 50% dominant
6. **aa × aa**: All offspring are aa → 0% dominant

The solution calculates all possible pairs and their probabilities, then sums up the cases where the offspring would have a dominant phenotype.

**Time Complexity:** O(1) - constant time calculation
**Space Complexity:** O(1) - constant space usage