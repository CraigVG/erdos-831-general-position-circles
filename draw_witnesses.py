"""Generate the two TikZ panels from the radical formulas in Section 2."""
from pathlib import Path
from sympy import Rational, sqrt, prod


def point(x, y):
    return f"({float(x):.8f},{float(y):.8f})"


u = (4 - sqrt(6)) / 10
x = sqrt(u)
parameters = [sqrt((1 + z) / (1 - z)) for z in
              (x, x * (10 * u - 7) / (7 * u - 4), -2 * x)]
K = prod(parameters)
# Separate panels have equal x/y scales. Clip the unbounded branches.
lines = [r"\begin{tikzpicture}[x=0.50cm,y=0.50cm]",
         r"\clip (-4.7,-4.7) rectangle (4.7,4.7);"]
for sign in (-1, 1):
    curve = [point(sign * t / 100, sign * K * 100 / t) for t in range(15, 475, 2)]
    lines.append(r"\draw[gray] plot coordinates {" + " ".join(curve) + "};")
for a in parameters:
    ends = [point(sign * a, sign * K / a) for sign in (-1, 1)]
    lines.append(r"\draw[thin,gray,dashed] " + " -- ".join(ends) + ";")
    lines.extend(r"\fill " + end + " circle (2pt);" for end in ends)
lines.extend([r"\end{tikzpicture}\qquad", r"\begin{tikzpicture}[x=1.05cm,y=1.05cm]",
              r"\useasboundingbox (-2.24,-2.24) rectangle (2.24,2.24);"])
a, b = Rational(1, 2), 1 - sqrt(33) / 6
for triangle in [[(2, 0), (-1, 1), (-1, -1)],
                 [(2*a, 2*b), (-a-3*b, a-b), (-a+3*b, -a-b)]]:
    vertices = [point(h, sqrt(3)*k) for h, k in triangle]
    h, k = triangle[0]
    radius = float(sqrt(h*h + 3*k*k))
    lines.append(r"\draw[gray,dashed] (0,0) circle (" + f"{radius:.8f});")
    lines.append(r"\draw " + " -- ".join(vertices) + " -- cycle;")
    lines.extend(r"\fill " + vertex + " circle (2pt);" for vertex in vertices)
lines.extend([r"\fill (0,0) circle (2pt);", r"\end{tikzpicture}"])
Path(__file__).with_name("witness-figure.tex").write_text("\n".join(lines) + "\n")
