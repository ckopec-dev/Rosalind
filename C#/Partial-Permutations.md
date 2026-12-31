# Rosalind Problem: Partial Permutations

## Problem Statement
Partial permutations are an ordered arrangement of k objects chosen from a set of n objects, where the order matters and repetition is not allowed.

Given: Positive integers n and k such that 100 ≥ n > 0 and 10 ≥ k > 0.

Return: The total number of partial permutations P(n,k), modulo 1,000,000.

## Solution

```csharp
using System;
using System.Numerics;

class Program
{
    static void Main()
    {
        // Read input from console
        string[] input = Console.ReadLine().Split(' ');
        int n = int.Parse(input[0]);
        int k = int.Parse(input[1]);
        
        // Calculate partial permutations P(n,k) = n! / (n-k)!
        BigInteger result = PartialPermutations(n, k);
        
        // Return result modulo 1,000,000
        Console.WriteLine(result % 1000000);
    }
    
    static BigInteger PartialPermutations(int n, int k)
    {
        if (k > n) return 0;
        if (k == 0) return 1;
        
        BigInteger result = 1;
        
        // Calculate n * (n-1) * (n-2) * ... * (n-k+1)
        for (int i = n - k + 1; i <= n; i++)
        {
            result *= i;
        }
        
        return result;
    }
}
```

## Explanation

### Approach
The problem asks us to calculate the number of partial permutations P(n,k), which represents the number of ways to arrange k objects from a set of n objects where order matters and repetition is not allowed.

The mathematical formula for partial permutations is:
**P(n,k) = n! / (n-k)! = n × (n-1) × (n-2) × ... × (n-k+1)**

### Key Points
1. **Modular Arithmetic**: Since the result can be very large, we take the modulo 1,000,000 at the end
2. **BigInteger Usage**: We use `BigInteger` to handle potentially large numbers that exceed standard integer limits
3. **Efficient Calculation**: Instead of calculating factorials separately and then dividing, we directly compute the product n × (n-1) × ... × (n-k+1)

### Algorithm Steps
1. Read input values n and k
2. Calculate P(n,k) using the formula n × (n-1) × ... × (n-k+1)
3. Return the result modulo 1,000,000

### Example
For n=5, k=3:
- P(5,3) = 5 × 4 × 3 = 60
- Result: 60 % 1,000,000 = 60

The solution handles edge cases like k > n (returns 0) and k = 0 (returns 1) correctly.