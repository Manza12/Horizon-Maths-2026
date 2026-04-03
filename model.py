import sympy as sp


class Automaton:
    """
    Weighted finite automaton over a finite alphabet.

    M[i, j] = number of letters taking state j to state i.
    v0[i]   = number of valid one-letter words ending in state i.

    """

    def __init__(self, M: sp.Matrix, v0: sp.Matrix,
                 states: list[str], alphabet: list[str],
                 transitions: dict,
                 name: str = ""):
        """
        transitions : dict (from_state, to_state) -> list of valid symbols.
                      Use "__start__" as from_state for initial transitions.
        """
        self.M = M
        self.v0 = v0
        self.states = states
        self.alphabet = alphabet
        self.transitions = transitions
        self.name = name

    def count(self, length: int) -> sp.Integer:
        """Exact number of valid words of the given length."""
        if length == 0:
            return sp.Integer(1)
        vL = self.M ** (length - 1) * self.v0
        return sum(vL)

    def count_sequence(self, max_length: int) -> list:
        return [self.count(length) for length in range(max_length + 1)]

    def generating_function(self, var: str = "z") -> sp.Expr:
        """
        Rational GF: F(z) = sum_{L>=0} count(L) z^L.

        Via Neumann series: F(z) = 1 + z * 1^T (I - zM)^{-1} v0.
        """
        z = sp.Symbol(var)
        n = len(self.states)
        resolvent = (sp.eye(n) - z * self.M).inv()
        F = 1 + z * (sp.ones(1, n) * resolvent * self.v0)[0]
        return sp.simplify(F)

    def eigenvalues(self) -> dict:
        return self.M.eigenvals()

    def generate(self, length: int):
        """Yield all valid words of the given length as strings."""
        if length == 0:
            yield ""
            return

        # Build adjacency: state -> [(symbol, next_state)]
        adj = {}
        for (src, tgt), symbols in self.transitions.items():
            adj.setdefault(src, []).extend((sym, tgt) for sym in symbols)

        def _extend(word, state):
            if len(word) == length:
                yield word
                return
            for sym, _tgt in adj.get(state, []):
                yield from _extend(word + sym, _tgt)

        for sym, tgt in adj.get("__start__", []):
            yield from _extend(sym, tgt)

    def reduce(self, partition: list[list[str]]) -> sp.Matrix:
        """
        Return the reduced transition matrix for a given partition of states.

        Each group in the partition is collapsed into a single state.
        M' = P M P^+ where P^+ is the uniform right pseudo-inverse.
        """
        idx = {s: i for i, s in enumerate(self.states)}
        groups = [[idx[s] for s in group] for group in partition]
        m = len(groups)
        n = len(self.states)

        P  = sp.zeros(m, n)
        Pt = sp.zeros(n, m)
        for k, group in enumerate(groups):
            for i in group:
                P[k, i]  = 1
                Pt[i, k] = sp.Rational(1, len(group))

        return P * self.M * Pt

    def __repr__(self):
        return f"{self.__class__.__name__}({self.name!r})\nM =\n{self.M}"


class Rhythm(Automaton):
    """
    Rhythms over {o, c, x}.

    o -> o, x
    x -> o, c, x
    c -> o, c, x
    Words cannot start with c.
    """

    STATES    = ["o", "c", "x"]
    ALPHABET  = ["o", "c", "x"]
    TRANSITIONS = {
        ("__start__", "o"): ["o"],
        ("__start__", "x"): ["x"],
        ("o", "o"): ["o"],
        ("o", "x"): ["x"],
        ("x", "o"): ["o"],
        ("x", "x"): ["x"],
        ("x", "c"): ["c"],
        ("c", "o"): ["o"],
        ("c", "x"): ["x"],
        ("c", "c"): ["c"],
    }

    def __init__(self):
        M = sp.Matrix([
            [1, 1, 1],  # to o
            [1, 1, 1],  # to x
            [0, 1, 1],  # to c
        ])
        v0 = sp.Matrix([1, 1, 0])
        super().__init__(M, v0, self.STATES, self.ALPHABET,
                         self.TRANSITIONS, name="Rhythm")




# Helpers for pitch naming
# Letters excluding O/o (reserved for silence), in order A B C D ...
_UPPER = [c for c in "ABCDEFGHIJKLMNPQRSTUVWXYZ"]  # 25 letters, no O
_LOWER = [c for c in "abcdefghijklmnpqrstuvwxyz"]  # 25 letters, no o

def _pitch_symbols(n: int) -> list[tuple[str, str]]:
    """
    Return [(attack_symbol, continuation_symbol), ...] for n pitches.
    Uses (A/a, B/b, ...) for n <= 25, else (x1/c1, x2/c2, ...).
    """
    if n <= 25:
        return [(_UPPER[i], _LOWER[i]) for i in range(n)]
    return [(f"x{i+1}", f"c{i+1}") for i in range(n)]


class Melody(Automaton):
    """
    Melodies over n pitches, at most 1 simultaneously active.

    States: o, A, a, ..., Z, z  (2n+1 states)
    where upper case letters mean attack and lower case letter mean continuation

    Transitions:
      o  -> o, A, ..., Z
      A  -> o, A, a, ..., Z, z
      a  -> o, A, a, ..., Z, z

    Words cannot start with lower case.
    """

    def __init__(self, n_pitches: int):
        self.n_pitches = n_pitches
        pairs = _pitch_symbols(n_pitches)
        states = ["o"] + [s for X, c in pairs for s in (X, c)]
        size = 2 * n_pitches + 1

        attack_idx = [1 + 2 * i for i in range(n_pitches)]
        cont_idx = [2 + 2 * i for i in range(n_pitches)]

        # start from all-ones, then zero out invalid continuations:
        # c_i is only reachable from X_i or c_i itself
        M = sp.ones(size, size)
        for ci in cont_idx:
            for j in range(size):
                if j not in (ci - 1, ci):
                    M[ci, j] = 0

        # o and attacks are valid starts; continuations are not
        v0 = sp.zeros(size, 1)
        v0[0] = 1
        for ai in attack_idx:
            v0[ai] = 1

        # transitions for generation
        transitions = {("__start__", "o"): ["o"]}
        transitions |= {("__start__", X): [X] for X, _ in pairs}
        transitions |= {("o", "o"): ["o"]}
        transitions |= {("o", X): [X] for X, _ in pairs}
        for X, c in pairs:
            for src in (X, c):
                transitions[(src, "o")] = ["o"]
                transitions |= {(src, X2): [X2] for X2, _ in pairs}
                transitions[(src, c)] = [c]

        super().__init__(M, v0, states, states[:], transitions,
                         name=f"Melody(n={n_pitches})")


if __name__ == "__main__":
    from display import print_automaton, matrix_str

    r = Rhythm()
    print_automaton(r)

    print("\nReduced matrix (o | c,x):")
    print(matrix_str(r.reduce([["o"], ["c", "x"]])))

    l = 3
    print(f"\n=== Rhythm: all words of length {l} ===")
    words = list(r.generate(l))
    print(f"  {len(words)} words:")
    for w in words:
        print("   ", " ".join(w))

    print()
    n_letters = 3
    l = 2
    melody = Melody(n_letters)
    print_automaton(melody)

    print(f"\n=== Melody({n_letters}): all words of length {l} ===")
    words = list(melody.generate(l))
    print(f"  {len(words)} words:")
    for w in words:
        print("   ", " ".join(w))