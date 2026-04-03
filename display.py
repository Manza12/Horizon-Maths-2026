import sympy as sp


def matrix_str(M: sp.Matrix) -> str:
    """Print a sympy matrix as a plain grid with | borders."""
    rows = M.tolist()
    # Convert each entry to string
    str_rows = [[str(e) for e in row] for row in rows]
    col_widths = [max(len(r[j]) for r in str_rows) for j in range(M.cols)]
    lines = []
    for row in str_rows:
        cells = "  ".join(cell.rjust(w) for cell, w in zip(row, col_widths))
        lines.append(f"|{cells}|")
    return "\n".join(lines)


def expr_str(expr: sp.Expr) -> str:
    """
    Print a rational sympy expression as numer/denom on one line,
    with unicode for square roots.
    """
    expr = sp.simplify(expr)

    def _term(e):
        e = sp.nsimplify(e, rational=False)
        s = str(e)
        # Replace sqrt(n) with √n
        import re
        s = re.sub(r'sqrt\((\d+)\)', lambda m: f'√{m.group(1)}', s)
        s = s.replace('**', '^')
        s = re.sub(r'(\d)\*([a-zA-Z])', r'\1\2', s)
        return s

    if isinstance(expr, sp.Rational) or expr.is_number:
        return _term(expr)

    n, d = sp.fraction(expr)
    if d == 1:
        return _term(n)
    return f"({_term(n)})/({_term(d)})"


def eigenvalues_str(evals: dict) -> str:
    """Print eigenvalues with multiplicities, using unicode roots."""
    import re
    lines = []
    for val, mult in evals.items():
        s = str(sp.simplify(val))
        s = re.sub(r'sqrt\((\d+)\)', lambda m: f'√{m.group(1)}', s)
        suffix = f"  (mult {mult})" if mult > 1 else ""
        lines.append(f"  {s}{suffix}")
    return "\n".join(lines)


def print_automaton(automaton) -> None:
    """Print a full summary of an automaton."""
    print(f"=== {automaton.name} ===")

    print("\nTransition matrix:")
    print(matrix_str(automaton.M))

    print("\nEigenvalues:")
    print(eigenvalues_str(automaton.eigenvalues()))

    print("\nGenerating function:")
    print(f"  {expr_str(automaton.generating_function())}")