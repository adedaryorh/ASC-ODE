"""Plot the traces created by ch17 from its output directory."""
from common import spring_comparison

spring_comparison(
    'Ch17: Compare explicit and improved Euler', [16, 64],
    [('explicit', 'Explicit Euler'), ('midpoint', 'Improved Euler')],
    "spring-comparison.png",
)
