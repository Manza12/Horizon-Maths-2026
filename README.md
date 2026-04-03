# Horizon Maths 2026 : Mathématiques et musique

Code accompanying the talk:
**"Word theory and music: an application to the combinatorics of rhythms and melodies"**
by Gonzalo Romero-García (EPITA, Paris)

Presented at [Horizon Maths 2026](https://sciencesmaths-paris.fr/f/actualites-fr/horizon-maths-2026-mathematiques-et-musique),
IHP, Paris, April 9–10, 2026.

## Overview

We count musical objects (rhythms, melodies, polyphonies) of a given length
using formal language theory and automata. Valid musical sequences form rational
languages whose counting is governed by the eigenvalues of a transition matrix.

A sequence is a word over `{o, c, x}`:
- `o` : silence
- `x` : note attack
- `c` : note continuation (must follow `x` or `c`)

## Structure

```
music_counting/
├── model.py      # Automaton base class and Rhythm
└── display.py    # Pretty-printing (matrices, eigenvalues, generating functions)
```

## Setup

```bash
pip install sympy
```

## Usage

```python
from model import Rhythm
from display import print_automaton, matrix_str

r = Rhythm()
print_automaton(r)

# Count words of length L
r.count(8)          # -> 1597

# Enumerate all words of length 3
list(r.generate(3)) # -> ['ooo', 'oox', 'oxo', ...]

# Reduce by grouping states
print(matrix_str(r.reduce([["o"], ["c", "x"]])))
```