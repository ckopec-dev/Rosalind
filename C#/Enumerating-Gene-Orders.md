# Rosalind Problem: Enumerating Gene Orders (PERM)

## Problem Description
Given a positive integer n ≤ 7, return the total number of permutations of length n, followed by a list of all such permutations (in any order).

## Solution in C#

```csharp
using System;
using System.Collections.Generic;
using System.Linq;

class Program
{
    static void Main()
    {
        // Read input
        int n = int.Parse(Console.ReadLine());
        
        // Generate all permutations
        List<int> numbers = Enumerable.Range(1, n).ToList();
        List<List<int>> permutations = new List<List<int>>();
        
        GeneratePermutations(numbers, new List<int>(), permutations);
        
        // Output results
        Console.WriteLine(permutations.Count);
        foreach (var perm in permutations)
        {
            Console.WriteLine(string.Join(" ", perm));
        }
    }
    
    static void GeneratePermutations(List<int> available, List<int> current, List<List<int>> result)
    {
        if (available.Count == 0)
        {
            result.Add(new List<int>(current));
            return;
        }
        
        for (int i = 0; i < available.Count; i++)
        {
            int element = available[i];
            current.Add(element);
            available.RemoveAt(i);
            
            GeneratePermutations(available, current, result);
            
            // Backtrack
            current.RemoveAt(current.Count - 1);
            available.Insert(i, element);
        }
    }
}
```

## Alternative Solution Using Built-in Methods

```csharp
using System;
using System.Collections.Generic;
using System.Linq;

class Program
{
    static void Main()
    {
        int n = int.Parse(Console.ReadLine());
        
        // Create list of numbers 1 to n
        var numbers = Enumerable.Range(1, n).ToList();
        
        // Generate all permutations
        var permutations = GetPermutations(numbers);
        
        // Output results
        Console.WriteLine(permutations.Count);
        foreach (var perm in permutations)
        {
            Console.WriteLine(string.Join(" ", perm));
        }
    }
    
    static List<List<int>> GetPermutations(List<int> list)
    {
        if (list.Count == 1) return new List<List<int>> { new List<int>(list) };
        
        var result = new List<List<int>>();
        
        for (int i = 0; i < list.Count; i++)
        {
            int element = list[i];
            var remaining = list.Where((_, index) => index != i).ToList();
            
            foreach (var perm in GetPermutations(remaining))
            {
                var newPerm = new List<int> { element };
                newPerm.AddRange(perm);
                result.Add(newPerm);
            }
        }
        
        return result;
    }
}
```

## Explanation

### Approach
1. **Input Processing**: Read the integer n from standard input
2. **Permutation Generation**: Use backtracking to generate all possible permutations of numbers 1 through n
3. **Output Format**: First print the total count of permutations, then each permutation on a separate line

### Key Points
- The number of permutations of n elements is n! (n factorial)
- For n=3, there are 3! = 6 permutations: (1,2,3), (1,3,2), (2,1,3), (2,3,1), (3,1,2), (3,2,1)
- The backtracking approach ensures we explore all possible arrangements
- Each permutation is stored as a list and printed in the required format

### Time Complexity
- **Time**: O(n! × n) where n! is the number of permutations and n is the time to copy each permutation
- **Space**: O(n! × n) for storing all permutations

### Sample Input/Output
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