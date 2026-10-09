import math

K = 0.410
H = 0.780
db_len = 48502.0
num_seqs = 1.0

def blastcpp_effective(m_orig, n_orig=db_len, num_seqs=num_seqs):
    l = 0.0
    for _ in range(100):
        m_prime = max(1.0, m_orig - l)
        n_prime = max(1.0, n_orig - num_seqs * l)
        search_space = K * m_prime * n_prime
        if search_space <= 1.0:
            l = 0.0
            break
        l_next = math.log(search_space) / H
        if m_orig > 1.0:
            l_next = min(l_next, m_orig - 1.0)
        l_next = max(0.0, l_next)
        if abs(l_next - l) < 1e-6:
            l = l_next
            break
        l = l_next
    m_eff = max(1.0, m_orig - l)
    n_eff = max(1.0, n_orig - num_seqs * l)
    return l, m_eff, n_eff, m_eff * n_eff

print("=== blastcpp exact calculations ===")
for m in [100, 200, 300, 400, 500, 600, 700, 800, 900, 1000]:
    l, m_eff, n_eff, ss = blastcpp_effective(float(m))
    print(f"m={m:4d}: L={l:7.3f}, m'={m_eff:8.3f}, n'={n_eff:9.3f}, search_space={ss:12.3f}")
