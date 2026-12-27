# Rosalind Problem: Calculating Expected Offspring

## Problem Description
For a random variable X taking on values 1, 2, ..., n, the expected value of X is E(X) = Σ(i × P(X = i)). In other words, we multiply each value by its probability, then sum the results.

Given: Six non-negative integers, each of which does not exceed 20,000. The integers correspond to the number of couples in a population possessing each genotype pairing for a given factor. In order, the six given integers represent the number of couples having the following genotypes:

1. AA-AA
2. AA-Aa
3. AA-aa
4. Aa-Aa
5. Aa-aa
6. aa-aa

Return: The expected number of offspring displaying the dominant phenotype in the next generation, under the assumption that every couple has exactly two offspring.

## Solution Approach
For each genotype pairing, we need to calculate the probability of producing an offspring with the dominant phenotype (A_), then multiply by 2 (since each couple has 2 offspring) and sum all results.

- AA-AA → 100% chance of dominant phenotype (2 offspring = 2 dominant)
- AA-Aa → 100% chance of dominant phenotype (2 offspring = 2 dominant)  
- AA-aa → 100% chance of dominant phenotype (2 offspring = 2 dominant)
- Aa-Aa → 75% chance of dominant phenotype (2 offspring = 1.5 dominant)
- Aa-aa → 50% chance of dominant phenotype (2 offspring = 1 dominant)
- aa-aa → 0% chance of dominant phenotype (2 offspring = 0 dominant)

## C# Solution

```csharp
using System;
using System.IO;
using System.Linq;

public class Program
{
    public static void Main()
    {
        // Read input from file or console
        string input = Console.ReadLine();
        int[] counts = input.Split(' ').Select(int.Parse).ToArray();
        
        // Expected offspring with dominant phenotype for each genotype pair
        double expectedOffspring = 
            counts[0] * 2.0 +  // AA-AA: 100% → 2 offspring dominant
            counts[1] * 2.0 +  // AA-Aa: 100% → 2 offspring dominant  
            counts[2] * 2.0 +  // AA-aa: 100% → 2 offspring dominant
            counts[3] * 1.5 +  // Aa-Aa: 75% → 1.5 offspring dominant
            counts[4] * 1.0 +  // Aa-aa: 50% → 1 offspring dominant
            counts[5] * 0.0;   // aa-aa: 0% → 0 offspring dominant
        
        Console.WriteLine(expectedOffspring);
    }
}
```

## Alternative Solution with File Input

```csharp
using System;
using System.IO;
using System.Linq;

public class ExpectedOffspring
{
    public static void Main()
    {
        // Read from file (assuming input.txt contains the six integers)
        string[] lines = File.ReadAllLines("input.txt");
        int[] counts = lines[0].Split(' ').Select(int.Parse).ToArray();
        
        // Calculate expected offspring
        double result = CalculateExpectedOffspring(counts);
        
        Console.WriteLine(result);
    }
    
    public static double CalculateExpectedOffspring(int[] counts)
    {
        // Each pair contributes to the expected number of dominant offspring
        // Multipliers represent probability of dominant phenotype for each case:
        // AA-AA: 1.0 (2 offspring = 2 dominant)
        // AA-Aa: 1.0 (2 offspring = 2 dominant)
        // AA-aa: 1.0 (2 offspring = 2 dominant) 
        // Aa-Aa: 0.75 (2 offspring = 1.5 dominant)
        // Aa-aa: 0.5 (2 offspring = 1 dominant)
        // aa-aa: 0.0 (2 offspring = 0 dominant)
        
        double[] multipliers = { 1.0, 1.0, 1.0, 0.75, 0.5, 0.0 };
        
        double expectedOffspring = 0;
        for (int i = 0; i < counts.Length; i++)
        {
            expectedOffspring += counts[i] * multipliers[i] * 2.0; // 2 offspring per couple
        }
        
        return expectedOffspring;
    }
}
```

## Example

**Input:** `1 0 0 1 0 1`

**Calculation:**
- AA-AA: 1 × 1.0 × 2 = 2
- AA-Aa: 0 × 1.0 × 2 = 0  
- AA-aa: 0 × 1.0 × 2 = 0
- Aa-Aa: 1 × 0.75 × 2 = 1.5
- Aa-aa: 0 × 0.5 × 2 = 0
- aa-aa: 1 × 0.0 × 2 = 0

**Output:** `3.5`

The expected number of offspring displaying the dominant phenotype is **3.5**.