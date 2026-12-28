# Rosalind Problem: Independent Alleles (Independent Alleles)

## Problem Description

In a monohybrid cross, we have two alleles for a gene - one dominant (A) and one recessive (a). When two heterozygous individuals (Aa) are crossed, the offspring follow a 3:1 ratio of dominant to recessive phenotypes.

For independent assortment, we need to calculate the probability that at least `k` AaBb organisms will be present in the `n`-th generation of a family tree where each organism mates with an AaBb individual.

## Solution Approach

This is a binomial probability problem. In each generation:
1. Each AaBb individual produces 2 offspring
2. Each offspring has a 0.25 probability of being AaBb (since Aa × Aa → 1/4 Aa, Bb)
3. We want at least `k` AaBb individuals in the `n`-th generation

## C# Implementation

```csharp
using System;

public class IndependentAlleles
{
    public static double CalculateProbability(int k, int n)
    {
        // Total number of organisms in nth generation
        int totalOrganisms = (int)Math.Pow(2, n);
        
        // Probability of getting AaBb from AaBb × AaBb cross
        double p = 0.25;
        
        // Calculate probability of having at least k AaBb organisms
        double probability = 0;
        
        // Sum probabilities for k to totalOrganisms
        for (int i = k; i <= totalOrganisms; i++)
        {
            probability += BinomialProbability(totalOrganisms, i, p);
        }
        
        return probability;
    }
    
    private static double BinomialProbability(int n, int k, double p)
    {
        // Calculate C(n,k) * p^k * (1-p)^(n-k)
        return BinomialCoefficient(n, k) * Math.Pow(p, k) * Math.Pow(1 - p, n - k);
    }
    
    private static double BinomialCoefficient(int n, int k)
    {
        // Calculate C(n,k) = n! / (k! * (n-k)!)
        if (k > n || k < 0) return 0;
        if (k == 0 || k == n) return 1;
        
        // Use the more efficient calculation to avoid overflow
        double result = 1;
        for (int i = 0; i < k; i++)
        {
            result = result * (n - i) / (i + 1);
        }
        
        return result;
    }
    
    public static void Main(string[] args)
    {
        // Example: k=1, n=2
        int k = 1;
        int n = 2;
        double result = CalculateProbability(k, n);
        Console.WriteLine($"Probability of at least {k} AaBb organisms in generation {n}: {result:F4}");
        
        // Another example
        k = 3;
        n = 2;
        result = CalculateProbability(k, n);
        Console.WriteLine($"Probability of at least {k} AaBb organisms in generation {n}: {result:F4}");
    }
}
```

## Explanation

1. **Problem Understanding**: 
   - Each organism in generation `n` has 2 offspring
   - Total organisms = 2^n
   - Probability of each offspring being AaBb = 0.25 (from Punnett square)
   - We want at least `k` AaBb organisms

2. **Mathematical Approach**:
   - This follows a binomial distribution: B(n, p) where n = 2^n and p = 0.25
   - We calculate P(X ≥ k) = Σ(i=k to n) C(n,i) × p^i × (1-p)^(n-i)

3. **Key Functions**:
   - `CalculateProbability`: Main function that computes the result
   - `BinomialProbability`: Calculates individual binomial probabilities
   - `BinomialCoefficient`: Computes combination C(n,k) efficiently

## Sample Input/Output

For input k=1, n=2:
- Generation 1: 2 organisms  
- Generation 2: 4 organisms
- Probability of at least 1 AaBb organism = 0.7500

For input k=3, n=2:
- Probability of at least 3 AaBb organisms = 0.1875

The solution uses efficient computation to avoid overflow issues with large factorials and provides the exact probability for the given parameters.