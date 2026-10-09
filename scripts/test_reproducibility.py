import json
import random
from pathlib import Path

# Check determinism of generate_random_db and generate_planted_queries
rng = random.Random(42)
bases = ['A', 'C', 'G', 'T']
db_len = 5_000_000
chunk_size = 100_000
db_chunks = []
for _ in range(db_len // chunk_size):
    db_chunks.append("".join(rng.choice(bases) for _ in range(chunk_size)))
db_seq = "".join(db_chunks)

rng_q = random.Random(12345)
with open("data/sensitivity_truth.json") as f:
    saved_truth = json.load(f)

# First record: sens_L100_ID80_R000_Plus
first_t = saved_truth[0]
print("Saved first truth:", first_t)

s_start = rng_q.randint(0, db_len - 100 - 100)
print(f"Generated first s_start: {s_start + 1}, matches: {s_start + 1 == first_t['sstart']}")
