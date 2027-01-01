# Rosalind Problem: Enumerating Oriented Gene Orderings (PERM)

## Problem Statement
A permutation of length n is an ordering of the positive integers {1,2,…,n}. For example, π=(5,3,2,1,4) is a permutation of length 5.

Given: A positive integer n≤6.

Return: The total number of permutations of length n, followed by a list of all such permutations (in any order).

## Solution Approach
This is essentially finding all permutations of numbers from 1 to n. We'll use a recursive backtracking approach to generate all possible arrangements.

## C# Implementation

```csharp
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;

public class Program
{
    public static void Main()
    {
        // Read input
        int n = int.Parse(Console.ReadLine());
        
        // Generate all permutations
        List<List<int>> permutations = new List<List<int>>();
        List<int> currentPermutation = new List<int>();
        bool[] used = new bool[n + 1]; // Index 0 unused, 1 to n used
        
        GeneratePermutations(n, currentPermutation, used, permutations);
        
        // Output results
        Console.WriteLine(permutations.Count);
        foreach (var perm in permutations)
        {
            Console.WriteLine(string.Join(" ", perm));
        }
    }
    
    private static void GeneratePermutations(int n, List<int> current, bool[] used, List<List<int>> result)
    {
        // Base case: if current permutation is complete
        if (current.Count == n)
        {
            result.Add(new List<int>(current));
            return;
        }
        
        // Try each unused number
        for (int i = 1; i <= n; i++)
        {
            if (!used[i])
            {
                // Add number to current permutation
                current.Add(i);
                used[i] = true;
                
                // Recursively generate permutations
                GeneratePermutations(n, current, used, result);
                
                // Backtrack
                current.RemoveAt(current.Count - 1);
                used[i] = false;
            }
        }
    }
}
```

## Alternative Implementation Using LINQ

```csharp
using System;
using System.Collections.Generic;
using System.Linq;

public class Program
{
    public static void Main()
    {
        int n = int.Parse(Console.ReadLine());
        
        // Generate all permutations using LINQ
        var numbers = Enumerable.Range(1, n).ToList();
        var permutations = GetPermutations(numbers);
        
        Console.WriteLine(permutations.Count);
        foreach (var perm in permutations)
        {
            Console.WriteLine(string.Join(" ", perm));
        }
    }
    
    private static List<List<int>> GetPermutations(List<int> items)
    {
        if (items.Count == 1)
        {
            return new List<List<int>> { new List<int> { items[0] } };
        }
        
        var result = new List<List<int>>();
        
        for (int i = 0; i < items.Count; i++)
        {
            int current = items[i];
            var remaining = items.Where((_, index) => index != i).ToList();
            
            foreach (var perm in GetPermutations(remaining))
            {
                var newPerm = new List<int> { current };
                newPerm.AddRange(perm);
                result.Add(newPerm);
            }
        }
        
        return result;
    }
}
```

## Example Input/Output

**Input:**
```
3
```

**Output:**
```
6
1 2 3
1 3 2
2 1 3
2 3 1
3 1 2
3 2 1
```

## Explanation

1. **Input Processing**: Read the integer n from standard input
2. **Permutation Generation**: Use backtracking to generate all possible arrangements of numbers 1 through n
3. **Backtracking Algorithm**:
   - Keep track of which numbers are already used in current permutation
   - Try each unused number and add it to current permutation
   - Recursively generate permutations for remaining positions
   - Backtrack by removing the last added number and mark it as unused
4. **Output**: First print the total count of permutations (n!), then print each permutation

## Time and Space Complexity

- **Time Complexity**: O(n! × n) where n! is the number of permutations and n is the time to copy each permutation
- **Space Complexity**: O(n! × n) for storing all permutations

The solution handles the constraint that n ≤ 6 efficiently, as 6! = 720 which is manageable.