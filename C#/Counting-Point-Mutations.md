# Rosalind Problem: Counting Point Mutations (BA1G)

## Problem Statement
Given two strings s and t of equal length, count the number of positions where the characters differ (Hamming distance).

## Solution

```csharp
using System;
using System.IO;

class Program
{
    static void Main()
    {
        // Read input from file
        string[] lines = File.ReadAllLines("rosalind_hamm.txt");
        string s = lines[0];
        string t = lines[1];
        
        int mutations = CountPointMutations(s, t);
        Console.WriteLine(mutations);
    }
    
    static int CountPointMutations(string s, string t)
    {
        int count = 0;
        
        // Iterate through each position and compare characters
        for (int i = 0; i < s.Length; i++)
        {
            if (s[i] != t[i])
            {
                count++;
            }
        }
        
        return count;
    }
}
```

## Explanation

1. **Input Reading**: The program reads two DNA strings from a file named "rosalind_hamm.txt"
2. **Algorithm**: 
   - Initialize a counter to zero
   - Iterate through each position in both strings
   - Compare characters at each position
   - Increment counter when characters differ
3. **Output**: Returns the total count of differing positions (Hamming distance)

## Example

**Input:**
```
GAGCCTACTAACGGGAT
CATCGGTATCGGCCCTA
```

**Process:**
- Position 0: G vs C → Different (+1)
- Position 1: A vs A → Same
- Position 2: G vs T → Different (+1)
- ...and so on...

**Output:** `7`

## Time and Space Complexity
- **Time Complexity**: O(n) where n is the length of the strings
- **Space Complexity**: O(1) additional space

## Alternative Implementation (LINQ)

```csharp
using System;
using System.IO;
using System.Linq;

class Program
{
    static void Main()
    {
        string[] lines = File.ReadAllLines("rosalind_hamm.txt");
        string s = lines[0];
        string t = lines[1];
        
        int mutations = s.Zip(t, (c1, c2) => c1 != c2 ? 1 : 0).Sum();
        Console.WriteLine(mutations);
    }
}
```

This LINQ version uses `Zip` to pair corresponding characters and counts the differences in a more functional style.