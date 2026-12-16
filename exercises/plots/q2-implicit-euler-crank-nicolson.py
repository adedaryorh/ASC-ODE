"""Plot the traces created by ch17_implicit from its output directory."""
from common import spring_comparison

spring_comparison(
    'Ch17: Compare implicit Euler and Crank–Nicolson', [16, 64, 128],
    [('implicit', 'Implicit Euler'), ('cn', 'Crank–Nicolson')],
    "q2-implicit-euler-crank-nicolson.png",
)
