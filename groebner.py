import sympy as sp
from sympy import Mul, expand, symbols
import re
from itertools import combinations
from algebra_utils import str_to_expr, expr_to_string, word_to_expr, flip_sign_string, expand_powers

PATH_COORDS = {}

# Maps a symbol to a start and end node in a graph.
def register_generator(user_input: str):
    match = re.match(r"\s*([A-Za-z]\w*)\s*=\s*\(\s*(\d+)\s*,\s*(\d+)\s*\)\s*", user_input)
    if not match:
        raise ValueError("Input must look like: a = (1,2)")
    name, i, j = match.group(1), int(match.group(2)), int(match.group(3))
    symbol = sp.Symbol(name, commutative=False)
    PATH_COORDS[symbol] = (i, j)
    print(f"Registered {name}: {i}→{j}")
    return symbol

# Multiplies paths, returning 0 if the nodes do not connect.
def path_product(*factors):
    if not factors:
        return sp.Integer(1)
    for i in range(len(factors) - 1):
        f1, f2 = factors[i], factors[i + 1]
        if f1 not in PATH_COORDS or f2 not in PATH_COORDS:
            continue
        _, end = PATH_COORDS[f1]
        start, _ = PATH_COORDS[f2]
        if end != start:
            return sp.Integer(0)
    return sp.Mul(*factors, evaluate=False)

# Performs non-commutative division of one relation by another.
def divisor(rel_num, rel_den):
    if isinstance(rel_num, tuple):
        rel_num_str, tip_num = rel_num
    else:
        rel_num_str = rel_num
        parts = re.split(r'[-+]+', rel_num)
        tip_num = max(parts, key=lambda w: (len(w), w))

    if isinstance(rel_den, tuple):
        rel_den_str, tip_den = rel_den
    else:
        rel_den_str = rel_den
        parts = re.split(r'[-+]+', rel_den)
        tip_den = max(parts, key=lambda w: (len(w), w))

    if not tip_num or not tip_den or tip_den == '':
        return -1

    L1, L2 = len(tip_num), len(tip_den)
    found = False
    for start in range(0, L1 - L2 + 1):
        if tip_num[start:start + L2] == tip_den:
            left_str, right_str = tip_num[:start], tip_num[start + L2:]
            found = True
            break
    if not found: return -1

    expr_num, expr_den = str_to_expr(rel_num_str), str_to_expr(rel_den_str)
    expr_left, expr_right = str_to_expr(left_str), str_to_expr(right_str)

    factors = []
    if isinstance(expr_left, sp.Mul): factors.extend(expr_left.args)
    else: factors.append(expr_left)
    factors.append(expr_den)
    if isinstance(expr_right, sp.Mul): factors.extend(expr_right.args)
    else: factors.append(expr_right)

    subtract_term = sp.expand(path_product(*factors))
    remainder_expr = sp.expand(expr_num - subtract_term)
    string_remainder = str(remainder_expr).replace("*", "").replace(" ", "")
    string_remainder = expand_powers(string_remainder)

    if string_remainder in ("", "0"): return 0
    return string_remainder

# Reduces a list of relations against each other to simplify the set.
def tip_reduce(relationOriginal):
    relations = relationOriginal.copy()
    changed = True
    while changed:
        changed = False
        for i, j in combinations(range(len(relations)), 2):
            if i >= len(relations) or j >= len(relations): continue
            numR, denR = relations[i], relations[j]
            rem1 = divisor(numR[0], denR[1])
            if rem1 != 0 and rem1 != -1:
                parts = re.split(r'[-+]+', rem1)
                relations[j] = (rem1, max(parts, key=lambda w: (len(w), w)))
                changed = True; continue
            elif rem1 == 0:
                del relations[j]; changed = True; continue
            rem2 = divisor(denR[0], numR[1])
            if rem2 != 0 and rem2 != -1:
                parts = re.split(r'[-+]+', rem2)
                relations[i] = (rem2, max(parts, key=lambda w: (len(w), w)))
                changed = True; continue
            elif rem2 == 0:
                del relations[i]; changed = True; continue
        relations = [r for r in relations if r[0] != '' and r[1] != '']
    return relations

# Finds overlaps between two tips to create S-polynomials.
def find_overlaps(tipU, tipV, u, v):
    shared_characters = []
    for k in range(1, min(len(tipU), len(tipV)) + 1):
        if tipU[-k:] == tipV[:k]: shared_characters = [tipU[-k:]]
    if not shared_characters: return -1

    wordX, wordY = tipU.removesuffix(shared_characters[0]), tipV.removeprefix(shared_characters[0])
    exprRelI, exprRelJ = str_to_expr(u), str_to_expr(v)
    
    product1 = Mul(exprRelI, word_to_expr(wordY), evaluate=False)
    initialOverlap = expand(product1) + Mul(-1, word_to_expr(wordX), exprRelJ, evaluate=False)
    distributedOverlap = expand(initialOverlap)
    properOverlap = path_product(distributedOverlap)
    stringProperOverlap = expr_to_string(properOverlap)
    return str_to_expr(flip_sign_string(stringProperOverlap))

# Main loop to compute the complete Groebner Basis using Buchberger's algorithm.
def getGroebnerBasis(relationsIn):
    basis = relationsIn.copy()
    while True:
        changed = False
        for i in range(len(basis)):
            rel_i = basis[i]
            for j in range(i + 1, len(basis)):
                rel_j = basis[j]
                tips = [max(re.split(r'[+-]+', r), key=lambda w: (len(w), w)) for r in [rel_i, rel_j]]
                for pair in [(tips[0], tips[1], rel_i, rel_j), (tips[1], tips[0], rel_j, rel_i)]:
                    overlap = find_overlaps(*pair)
                    if overlap != 0 and overlap != -1:
                        remainder = expr_to_string(overlap)
                        for k in range(len(basis)):
                            r = divisor(remainder, basis[k])
                            if r == 0: remainder = 0; break
                            elif not isinstance(r, (int, float)) and r != -1: remainder = r
                        if remainder != 0 and remainder != -1 and remainder != '' and remainder not in basis:
                            basis.append(remainder); changed = True
        if not changed: break
    return basis