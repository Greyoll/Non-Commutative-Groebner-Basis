import re
from algebra_utils import flip_signs
from groebner import register_generator, tip_reduce, getGroebnerBasis

# CLI to register path generators and compute the Groebner Basis.
def main():
    print("Register path generators first (e.g. a = (1,2)). Enter ! when done.\n")
    while True:
        cmd = input("Path: ").strip()
        if cmd == "!": break
        if cmd: register_generator(cmd)

    relation_map = {}
    print("\nEnter relations now (enter ! to stop):")
    while True:
        relation = input("Relation: ").strip()
        if relation == "!": break
        if relation != "":
            parts = re.split(r'[-+]+', relation)
            largest_part = max(parts, key=lambda w: (len(w), w))
            relation_map[relation] = largest_part

    relation_map = flip_signs(relation_map)
    sorted_items = sorted(relation_map.items(), key=lambda kv: (len(kv[1]), kv[1]), reverse=True)
    tipReducedRelations = tip_reduce(sorted_items)
    relation_strings = [rel for rel, tip in tipReducedRelations]

    print("\nGroebner Basis:")
    print(getGroebnerBasis(relation_strings))

if __name__ == "__main__":
    main()