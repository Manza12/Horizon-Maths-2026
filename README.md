# Horizon Maths 2026 : Mathématiques et musique

Code accompanying the talk:
**"Word theory and music: an application to the combinatorics of rhythms and melodies"**
by Gonzalo Romero-García (EPITA, Paris)

Presented at [Horizon Maths 2026](https://sciencesmaths-paris.fr/f/actualites-fr/horizon-maths-2026-mathematiques-et-musique),
IHP, Paris, April 9–10, 2026.

## Overview

We count musical objects (rhythms and melodies) of a given length using formal
language theory and automata. Valid musical sequences form rational languages
whose counting is governed by the eigenvalues of a transition matrix.

## Alphabet

For rhythms (single voice), the alphabet is `{o, x, c}`:
- `o` : silence
- `x` : note attack
- `c` : note continuation (must follow `x` or `c`)

For melodies (n pitches, at most 1 simultaneous), the alphabet is `{o, A, a, B, b, ...}`:
- `o`        : silence
- `A`, `B`, … : attack of pitch A, B, …
- `a`, `b`, … : continuation of pitch A, B, … (must follow the corresponding attack or continuation)

## Structure

```
music_counting/
├── model.py      # Automaton base class, Rhythm, Melody
└── display.py    # Pretty-printing (matrices, eigenvalues, generating functions)
```

## Setup

```bash
pip install sympy
```

## Usage

```python
from model import Rhythm, Melody
from display import print_automaton, matrix_str

r = Rhythm()
print_automaton(r)

r.count(8)           # -> 1597
list(r.generate(3))  # -> ['ooo', 'oox', 'oxo', ...]
print(matrix_str(r.reduce([["o"], ["c", "x"]])))

m = Melody(3)        # 3 pitches: A/a, B/b, C/c
print_automaton(m)

m.count(4)
list(m.generate(2))  # -> ['oo', 'oA', 'oB', 'oC', 'Ao', ...]
```