"""Write the two TikZ figures of the note from the recorded output verify/cover_table.txt.

fig_scan.tikz     the scan of antipodal covers of K_n (n <= 1300) as a flow: feasibility filters, the test, and the
                  split of the 101 excluded arrays by earlier exclusions.
fig_covers.tikz   the 101 excluded arrays in the (n, r) plane, log scales, marked by earlier exclusion; dashed lines join the
                  members of the first two infinite families, circles mark those of the third, and the three arrays of
                  Geertsema-Godsil-Guo are labeled.
covers.tsv        the data of fig_covers: v, array, n, r, c2, delta, earlier exclusions, category.

Colors pA, pF, pG (Okabe-Ito) are defined in the note. Standard library only:
    python3 note/figures/mkfig.py
"""
import ast
from math import isqrt, log10
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parent.parent / 'verify' / 'cover_table.txt'


def read():
    rows, scan = [], None
    for line in SRC.read_text().splitlines():
        if line.startswith('scan:'):
            scan = ast.literal_eval(line[len('scan:'):].strip())
            continue
        p = line.split('\t')
        if len(p) < 12:
            continue
        v, arr, n, r, c2 = int(p[0]), p[1], int(p[2]), int(p[3]), int(p[4])
        rows.append(dict(v=v, arr=arr, n=n, r=r, c2=c2, delta=n - 2 - r * c2, bad=ast.literal_eval(p[9])))
    assert len(rows) == 101 and scan is not None
    return rows, scan


def category(bad):
    if any(m not in ('Dak', 'RC', 'K') for m in bad):
        return 'classical'
    if any(m in ('Dak', 'RC') for m in bad):
        return 'rank'
    if 'K' in bad:
        return 'koval'
    return 'outside'


def fmt(x):
    return f'{x:,}'.replace(',', '{,}')


# ---- Figure 1: the scan ------------------------------------------------------------------------------------
def fig_scan(rows, scan):
    cat = {c: sum(1 for x in rows if category(x['bad']) == c) for c in ('classical', 'rank', 'koval', 'outside')}
    both = sum(1 for x in rows if category(x['bad']) == 'classical' and any(m in ('Dak', 'RC') for m in x['bad']))
    assert scan['integral'] - scan['infeasible:mult'] - scan['infeasible:krein'] - scan['infeasible:absolute'] == scan['survivors']
    assert scan['survivors'] - scan['handshake (k a1 odd)'] == scan['kept']
    assert scan['kept and EXCLUDED'] == len(rows) == sum(cat.values())
    X = [0, 4.3, 8.6, 12.9]
    top = [f'{fmt(scan["integral"])} arrays with\\\\ integral eigenvalues',
           f'{fmt(scan["survivors"])} pass\\\\ integrality, Krein\\\\ and absolute bound',
           f'{fmt(scan["kept"])} pass the\\\\ handshake condition',
           f'\\textbf{{{len(rows)}}} fail the\\\\ 2-adic frame test']
    drop = [f'{fmt(scan["infeasible:mult"])} multiplicities\\\\ {scan["infeasible:krein"]} Krein\\\\ '
            f'{scan["infeasible:absolute"]} absolute bound',
            f'{scan["handshake (k a1 odd)"]} with $ka_1$ odd',
            f'{fmt(scan["kept and pass"])} pass the test']
    leaves = [('pA', f'{cat["classical"]} fail a classical\\\\ condition ({both} of them\\\\ also the rank congruence)'),
              ('pF', f'{cat["rank"]} more fail the\\\\ rank congruence'),
              ('pG', f'{cat["koval"]} more: fusion srg\\\\ excluded by \\cite[Thm.~1.1]{{K}}'),
              ('black', f'\\textbf{{{cat["outside"]}}} outside these\\\\ comparisons')]
    out = [r'\begin{tikzpicture}[every node/.style={font=\small},',
           r'  box/.style={draw,rounded corners=2pt,align=center,inner sep=3pt,fill=white,text width=3.3cm,minimum height=1.3cm},',
           r'  note/.style={align=center,font=\footnotesize,text=black!70},',
           r'  leaf/.style={draw,very thick,rounded corners=2pt,align=center,inner sep=2pt,fill=white,text width=3.3cm,minimum height=1.25cm,font=\footnotesize},',
           r'  arr/.style={->,thick}]']
    for i, (x, t) in enumerate(zip(X, top)):
        out.append(f'\\node[box] (t{i}) at ({x},0) {{{t}}};')
    for i in range(3):
        out.append(f'\\draw[arr] (t{i}) -- (t{i + 1});')
        xm = (X[i] + X[i + 1]) / 2
        out.append(f'\\draw[densely dotted,black!60] ({xm:.2f},0) -- ({xm:.2f},-0.8);')
        out.append(f'\\node[note,anchor=north] at ({xm:.2f},-0.8) {{removed:\\\\ {drop[i]}}};' if i < 2 else
                   f'\\node[note,anchor=north] at ({xm:.2f},-0.8) {{{drop[i]}}};')
    out.append(r'\draw[thick] (t3.south) -- (12.9,-2.75) -- (0,-2.75);')
    for x, (col, t) in zip(X, leaves):
        out.append(f'\\draw[arr] ({x},-2.75) -- ({x},-3.05);')
        out.append(f'\\node[leaf,draw={col},anchor=north] at ({x},-3.05) {{{t}}};')
    out.append(r'\end{tikzpicture}')
    (HERE / 'fig_scan.tikz').write_text('\n'.join(out) + '\n')


# ---- Figure 2: the 101 arrays in the (n, r) plane --------------------------------------------------------------
W, H = 12.4, 7.6
XMIN, XMAX = log10(18), log10(1400)
YMIN, YMAX = log10(1.6), log10(1600)


def px(n):
    return (log10(n) - XMIN) / (XMAX - XMIN) * W


def py(r):
    return (log10(r) - YMIN) / (YMAX - YMIN) * H


MARK = {
    'classical': r'\fill[pA,draw=white,line width=0.4pt] ({x:.3f},{y:.3f}) +(-2.5pt,-2.5pt) rectangle +(2.5pt,2.5pt);',
    'rank': r'\fill[pF,draw=white,line width=0.4pt] ({x:.3f},{y:.3f}) +(0,3.4pt) -- +(-3.1pt,-2.1pt) -- +(3.1pt,-2.1pt) -- cycle;',
    'koval': r'\fill[pG,draw=white,line width=0.4pt] ({x:.3f},{y:.3f}) +(0,3.5pt) -- +(3.2pt,0) -- +(0,-3.5pt) -- +(-3.2pt,0) -- cycle;',
    'outside': r'\fill[black,draw=white,line width=0.4pt] ({x:.3f},{y:.3f}) circle (2.6pt);',
}
LEGEND = [('classical', 'fails a classical condition'), ('rank', 'rank congruence (only)'),
          ('koval', r'fusion srg excluded by \cite[Thm.~1.1]{K}'), ('outside', 'outside these comparisons')]


def fig_covers(rows):
    out = [r'\begin{tikzpicture}[every node/.style={font=\footnotesize}]']
    # grid and ticks
    for n in (20, 50, 100, 200, 500, 1000):
        x = px(n)
        out.append(f'\\draw[black!12] ({x:.3f},0) -- ({x:.3f},{H});')
        out.append(f'\\draw[black!60] ({x:.3f},0) -- ({x:.3f},-0.08) node[below,black] {{{n}}};')
    for r in (2, 5, 10, 20, 50, 100, 200, 500, 1000):
        y = py(r)
        out.append(f'\\draw[black!12] (0,{y:.3f}) -- ({W},{y:.3f});')
        out.append(f'\\draw[black!60] (0,{y:.3f}) -- (-0.08,{y:.3f}) node[left,black] {{{r}}};')
    out.append(f'\\draw[black!60] (0,0) rectangle ({W},{H});')
    out.append(f'\\node[font=\\small] at ({W / 2},-0.75) {{$n$ (the cover is an $r$-fold cover of $K_n$)}};')
    out.append(f'\\node[font=\\small,rotate=90] at (-0.95,{H / 2}) {{fiber size $r$}};')
    # families: members joined by dashed guides
    fa = sorted((x for x in rows if x['r'] == 3 and x['delta'] == 2), key=lambda x: x['n'])
    fb = sorted((x for x in rows if x['delta'] == -3 and x['r'] == 4 * x['c2'] + 2), key=lambda x: x['n'])
    assert [x['v'] for x in fa] == [75, 867, 2523] and len(fb) == 9
    out.append(f'\\draw[pA!60!black,dashed,thick] ({px(fa[0]["n"]):.3f},{py(3):.3f}) -- ({px(fa[-1]["n"]):.3f},{py(3):.3f});')
    out.append(f'\\node[anchor=north,align=center] at ({(px(fa[0]["n"]) + px(fa[-1]["n"])) / 2:.3f},{py(3) - 0.08:.3f}) '
               r'{Theorem~\ref{thm:famA}: triple covers of $K_{q^2}$, $\delta=2$};')
    pts = []
    c = 2.0
    while c <= 17.0001:
        n = 4 * c * c + 2 * c - 1
        pts.append(f'({px(n):.3f},{py(4 * c + 2):.3f})')
        c += 0.25
    out.append(r'\draw[pA!60!black,dashed,thick] ' + ' -- '.join(pts) + ';')
    xb, yb = px(4 * 11 * 11 + 22 - 1), py(46)
    out.append(f'\\node[anchor=south east,align=right] at ({xb - 0.1:.3f},{yb + 0.15:.3f}) '
               r'{Theorem~\ref{thm:famB}: $(4c+2)$-fold covers,\\ $\delta=-3$};')
    fc = sorted((x for x in rows if x['r'] == 6 and x['n'] == 6 * x['c2'] - isqrt(x['c2'])
                 and isqrt(x['c2']) ** 2 == x['c2']), key=lambda x: x['n'])
    assert [x['v'] for x in fc] == [132, 870, 3540, 6006]
    out.append(f'\\node[anchor=south,align=center] at ({px(62):.3f},{py(6) + 0.06:.3f}) '
               r'{Theorem~\ref{thm:famC} (circled): $6$-fold covers of $K_{6q^2-q}$};')
    # points; the three coincident (n, r) pairs are drawn side by side
    seen, pos = {}, {}
    for x in sorted(rows, key=lambda x: (x['n'], x['r'], x['c2'])):
        k = (x['n'], x['r'])
        j = seen.get(k, 0)
        seen[k] = j + 1
        dx = 0.0 if j == 0 else 0.11
        if j == 0 and sum(1 for y in rows if (y['n'], y['r']) == k) > 1:
            dx = -0.11
        out.append(MARK[category(x['bad'])].format(x=px(x['n']) + dx, y=py(x['r'])))
        pos[(x['n'], x['r'], x['c2'])] = (px(x['n']) + dx, py(x['r']))
    for x in fc:
        cx, cy = pos[(x['n'], x['r'], x['c2'])]
        out.append(f'\\draw[pA!60!black,thick] ({cx:.3f},{cy:.3f}) circle (4.6pt);')
    # labels for the three arrays of Geertsema, Godsil and Guo
    for v, anchor in ((132, 'north west'), (574, 'south east'), (1720, 'south east')):
        x = next(y for y in rows if y['v'] == v)
        out.append(f'\\node[anchor={anchor},inner sep=3.5pt] at ({px(x["n"]):.3f},{py(x["r"]):.3f}) {{$v={v}$}};')
    # legend
    lx, ly = 0.25, H - 0.3
    out.append(f'\\fill[white,draw=black!40] ({lx - 0.1:.2f},{ly + 0.22:.2f}) rectangle ({lx + 6.0:.2f},{ly - 4 * 0.45 + 0.15:.2f});')
    for i, (cname, text) in enumerate(LEGEND):
        y = ly - i * 0.45
        out.append(MARK[cname].format(x=lx + 0.15, y=y))
        out.append(f'\\node[anchor=west] at ({lx + 0.35:.2f},{y:.2f}) {{{text}}};')
    out.append(r'\end{tikzpicture}')
    (HERE / 'fig_covers.tikz').write_text('\n'.join(out) + '\n')
    with open(HERE / 'covers.tsv', 'w') as f:
        f.write('v\tarray\tn\tr\tc2\tdelta\tearlier\tcategory\n')
        for x in rows:
            f.write(f'{x["v"]}\t{x["arr"]}\t{x["n"]}\t{x["r"]}\t{x["c2"]}\t{x["delta"]}\t'
                    f'{",".join(x["bad"])}\t{category(x["bad"])}\n')


if __name__ == '__main__':
    rows, scan = read()
    fig_scan(rows, scan)
    fig_covers(rows)
    print('wrote fig_scan.tikz, fig_covers.tikz, covers.tsv')
