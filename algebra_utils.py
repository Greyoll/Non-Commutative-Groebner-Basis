import sympy as sp
from sympy import Add, Mul, Pow, expand
import re
from functools import reduce
from operator import mul
from sympy.parsing.sympy_parser import parse_expr, standard_transformations, implicit_multiplication_application, split_symbols

# Global configuration for non-commutative parsing
transformations = (standard_transformations + (implicit_multiplication_application, split_symbols,))
symbol_map = {str(s): s for s in sp.symbols('a:z', commutative=False)}

# Converts a string (e.g., 'aba') into a SymPy expression.
def str_to_expr(string):
    string = string.strip()
    if string == "":
        return sp.Integer(1)
    return parse_expr(string, local_dict=symbol_map, transformations=transformations)

# Converts a SymPy expression back into a concatenated string (e.g., 'ab').
def expr_to_string(expr):
    if expr.is_Number:
        return ""
    if isinstance(expr, Add):
        return "+".join(expr_to_string(arg) for arg in expr.args)
    if isinstance(expr, Mul):
        parts = []
        for arg in expr.args:
            parts.append(expr_to_string(arg))
        return "".join(parts)
    if isinstance(expr, Pow):
        base, exp = expr.args
        if not exp.is_Integer:
            raise ValueError("Non-integer power in word")
        return expr_to_string(base) * int(exp)
    return str(expr)

# Converts a raw word string into a non-commutative product.
def word_to_expr(word):
    if not word:
        return sp.Integer(1)
    return reduce(mul, (symbol_map[ch] for ch in word))

# Ensures the leading term (tip) of each relation is positive.
def flip_signs(relations):
    new_relations = {}
    for relation, tip in relations.items():
        terms = re.findall(r'[+-]?[^+-]+', relation)
        tip_is_negative = False
        for term in terms:
            raw = term.lstrip('+-')
            if raw == tip:
                if term.startswith('-'):
                    tip_is_negative = True
                break
        if not tip_is_negative:
            new_relations[relation] = tip
            continue
        flipped = []
        for term in terms:
            if term.startswith('-'): flipped.append('+' + term[1:])
            elif term.startswith('+'): flipped.append('-' + term[1:])
            else: flipped.append('-' + term)
        result = ''.join(flipped)
        if result.startswith('+'): result = result[1:]
        new_relations[result] = tip
    return new_relations

# Finds the tip of a string and flips all signs if the tip is negative.
def flip_sign_string(relation):
    if not relation:
        return relation
    terms = re.findall(r'[+-]?[^+-]+', relation)
    parsed_terms = []
    for term in terms:
        term = term.strip()
        sign = 1
        if term.startswith('-'):
            sign = -1
            term = term[1:]
        elif term.startswith('+'):
            term = term[1:]
        m = re.match(r'(\d*)(.*)', term)
        coeff_str, monomial = m.groups()
        coeff = int(coeff_str) if coeff_str else 1
        coeff *= sign
        parsed_terms.append((coeff, monomial))
    if not parsed_terms:
        return relation
    tip_coeff, tip_monomial = max(parsed_terms, key=lambda x: x[1])
    if tip_coeff < 0:
        flipped_terms = []
        for coeff, monomial in parsed_terms:
            flipped_coeff = -coeff
            coeff_str = '' if abs(flipped_coeff) == 1 else str(abs(flipped_coeff))
            if flipped_coeff < 0: flipped_terms.append('-' + coeff_str + monomial)
            else: flipped_terms.append('+' + coeff_str + monomial)
        result = ''.join(flipped_terms)
        if result.startswith('+'): result = result[1:]
        return result
    return relation

# Expands shorthand notation like 'a2' into 'aa'.
def expand_powers(s):
    terms = re.findall(r'[+-]?[^+-]+', s)
    new_terms = []
    for term in terms:
        sign = term[0] if term.startswith(('+', '-')) else ''
        if sign: term = term[1:]
        expanded = ''
        for match in re.finditer(r'([A-Za-z])(\d*)', term):
            char = match.group(1)
            num = match.group(2)
            expanded += char * int(num) if num else char
        new_terms.append(sign + expanded)
    return ''.join(new_terms)