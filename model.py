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


if __name__ == "__main__":
    from display import print_automaton, matrix_str

    r = Rhythm()
    print_automaton(r)

    print("\nReduced matrix (o | c,x):")
    print(matrix_str(r.reduce([["o"], ["c", "x"]])))

    l = 3
    print(f"\n=== All words of length {l} ===")
    words = list(r.generate(l))
    print(f"  {len(words)} words:")
    for w in words:
        print("   ", " ".join(w))