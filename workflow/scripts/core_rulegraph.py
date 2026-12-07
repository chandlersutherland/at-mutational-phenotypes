"""Core-workflow rule graph for the README: `snakemake --rulegraph` minus the figure and table rules, with the
remaining rules grouped into one box per rule file (module).

Usage:
    snakemake all --rulegraph --forceall --nolock > rulegraph.dot
    python workflow/scripts/core_rulegraph.py rulegraph.dot | tred > docs/core_rulegraph.dot
    dot -Tsvg docs/core_rulegraph.dot -o docs/core_rulegraph.svg
    dot -Tpng -Gdpi=150 docs/core_rulegraph.dot -o docs/core_rulegraph.png
tred (Graphviz transitive reduction) drops edges already implied by a longer path, e.g. the reference feeding a rule
directly as well as through its upstream rules, so each arrow shown is one step but not every direct input is drawn.
"""
import re
import sys
from pathlib import Path

RULES_DIR = Path(__file__).resolve().parents[1] / 'rules'
SKIP_MODULES = {'figures', 'tables', 'Snakefile'}
# module order (top to bottom) and colours
MODULES = {
    'reference': ('Reference', '#e8e8e8'),
    'mapping': ('Mapping + duplex families', '#cfe2f3'),
    'germline': ('Germline variants', '#d9ead3'),
    'uni_ws': ('uni-1D/+ reference B (Ws-4 block)', '#fff2cc'),
    'pon': ('Panel of normals + masks', '#fce5cd'),
    'calling': ('DupCaller calling + burden', '#f4cccc'),
    'annotation': ('Annotation', '#d9d2e9'),
    'ma_lines': ('MA lines (Weng et al. 2019)', '#d0e0e3'),
    'cross_species': ('Other species (MSH2 / ATM)', '#ead1dc'),
}


def rule_module(rule):
    """Rule file a rule is defined in: plain `rule name:` first, then dynamic names (name: f'prefix_{...}')."""
    for smk in sorted(RULES_DIR.glob('*.smk')):
        text = smk.read_text()
        if re.search(rf'^\s*(rule|use rule \S+ as) {re.escape(rule)}\b', text, re.M):
            return smk.stem
        for prefix in re.findall(r"name:\s*f'([A-Za-z0-9_]+)\{", text):
            if rule.startswith(prefix):
                return smk.stem
    return 'Snakefile'


def main(path):
    text = Path(path).read_text()
    nodes = dict(re.findall(r'^\s*(\d+)\[label = "([^"]+)"', text, re.M))
    edges = re.findall(r'^\s*(\d+) -> (\d+)', text, re.M)
    module = {n: rule_module(r) for n, r in nodes.items()}
    unknown = sorted(nodes[n] for n, m in module.items() if m not in MODULES and m not in SKIP_MODULES)
    if unknown:
        sys.exit(f'rules with no module: {unknown}')
    keep = {n for n, m in module.items() if m in MODULES}

    out = ['digraph core {',
           '  graph [rankdir=TB, bgcolor=white, nodesep=0.25, ranksep=0.45, fontname="Helvetica", fontsize=14];',
           '  node [shape=box, style="rounded,filled", fillcolor=white, fontname="Helvetica", fontsize=10];',
           '  edge [color="#777777", arrowsize=0.6];']
    for mod, (label, colour) in MODULES.items():
        members = sorted((n for n in keep if module[n] == mod), key=lambda n: nodes[n])
        if not members:
            continue
        out.append(f'  subgraph cluster_{mod} {{')
        out.append(f'    label="{label}"; style="rounded,filled"; color="{colour}"; fillcolor="{colour}";')
        out.extend(f'    n{n} [label="{nodes[n]}"];' for n in members)
        out.append('  }')
    out.extend(f'  n{a} -> n{b};' for a, b in sorted(set(edges)) if a in keep and b in keep)
    out.append('}')
    print('\n'.join(out))


if __name__ == '__main__':
    main(sys.argv[1])
