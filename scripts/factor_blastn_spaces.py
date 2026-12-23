import math

db_len = 48502
num_seqs = 1

blastn_spaces = [
    (100, 4072824),
    (200, 8872755),
    (300, 13721255),
    (400, 18520888),
    (500, 23369288),
    (600, 28217688),
    (700, 33016923),
    (800, 37865223),
    (900, 42713523),
    (1000, 47561823)
]

print("=== Factoring BLAST+ search spaces ===")
for m, ss in blastn_spaces:
    # Solve (m - L) * (db_len - L) = ss
    # L^2 - (m + db_len) L + m*db_len - ss = 0
    b = m + db_len
    c = m * db_len - ss
    disc = b**2 - 4 * c
    L = (b - math.isqrt(disc)) // 2
    m_prime = m - L
    n_prime = db_len - L
    check = m_prime * n_prime
    print(f"m={m:4d}: L={L:2d}, m'={m_prime:4d}, n'={n_prime:5d}, m'*n'={check}, matches={check == ss}")
