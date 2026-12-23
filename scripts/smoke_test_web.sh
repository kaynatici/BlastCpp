#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

echo "=== Running blastcpp Web Frontend Smoke Test ==="
echo "Project root: ${ROOT_DIR}"

TEST_PORT=8999
DATA_DIR="${ROOT_DIR}/data"
WEB_DIR="${ROOT_DIR}/web"
BUILD_DIR="${ROOT_DIR}/build"

mkdir -p "${DATA_DIR}" "${WEB_DIR}"

# 1. Compile project if needed
if [[ ! -f "${BUILD_DIR}/blastcpp" || ! -f "${BUILD_DIR}/blastcpp_server" ]]; then
    echo "Building blastcpp targets..."
    cmake -B "${BUILD_DIR}" -S "${ROOT_DIR}" -DCMAKE_BUILD_TYPE=Release
    cmake --build "${BUILD_DIR}" --parallel "$(nproc 2>/dev/null || echo 2)"
fi

# 2. Create sample FASTA database for smoke testing
SAMPLE_FASTA="${DATA_DIR}/sample_ecoli.fasta"
cat << 'EOF' > "${SAMPLE_FASTA}"
>ecoli_k12_segment Escherichia coli complete genome segment
AGCTTTTCATTCTGACTGCAACGGGCAATATGTCTCTGTGTGGATTAAAAAAAGAGTGTCTGATAGCAGC
TTCTGAACTGGTTACCTGCCGTGAGTAAATTAAAATTTTATTGACTTAGGTCACTAAATACTTTAACCAA
TATAGGCATAGCGCACAGACAGATAAAAATTACAGAGTACACAACATCCATGAAACGCATTAGCACCACC
ATTACCACCACCATCACCATTACCACAGGTAACGGTGCGGGCTGATTACAGATTACAGATTACAGATTACA
GATTACAGATTACAGATTACAGATTACACCGTTAAGGCTGATTACAGATTACAGATTACAGATTACA
EOF

# 3. Build database index
echo "Building sample database index..."
"${BUILD_DIR}/blastcpp" makedb --in "${SAMPLE_FASTA}" --out "${DATA_DIR}/sample_ecoli" --word-size 11

# 4. Start blastcpp_server in background
echo "Starting blastcpp_server on port ${TEST_PORT}..."
"${BUILD_DIR}/blastcpp_server" --data-dir "${DATA_DIR}" --web-dir "${WEB_DIR}" --port "${TEST_PORT}" &
SERVER_PID=$!

cleanup() {
    echo "Stopping test server (PID: ${SERVER_PID})..."
    kill "${SERVER_PID}" 2>/dev/null || true
    wait "${SERVER_PID}" 2>/dev/null || true
}
trap cleanup EXIT

# Wait for server to become responsive
for i in {1..30}; do
    if curl -s "http://127.0.0.1:${TEST_PORT}/api/databases" > /dev/null 2>&1; then
        echo "Server is up and responsive."
        break
    fi
    sleep 0.2
done

# 5. Check static files
echo "Checking static web asset delivery..."
curl -f -s "http://127.0.0.1:${TEST_PORT}/index.html" | grep -q "blastcpp"
curl -f -s "http://127.0.0.1:${TEST_PORT}/results.html" | grep -q "blastcpp"
curl -f -s "http://127.0.0.1:${TEST_PORT}/style.css" | grep -q "var(--primary)"
curl -f -s "http://127.0.0.1:${TEST_PORT}/app.js" | grep -q "initIndexPage"
echo "  ✓ Static assets (HTML, CSS, JS) served successfully."

# 6. Check databases endpoint
echo "Checking GET /api/databases..."
DB_JSON=$(curl -f -s "http://127.0.0.1:${TEST_PORT}/api/databases")
echo "  Databases response: ${DB_JSON}"
echo "${DB_JSON}" | grep -q "sample_ecoli"
echo "  ✓ Database registry returned sample_ecoli."

# 7. Submit BLAST search job
echo "Submitting POST /api/blast search job..."
QUERY_PAYLOAD='{"query":">query_test\nGATTACAGATTACAGATTACAGATTACA","db":"sample_ecoli","evalue":10.0}'
SUBMIT_RESP=$(curl -f -s -X POST "http://127.0.0.1:${TEST_PORT}/api/blast" \
    -H "Content-Type: application/json" \
    -d "${QUERY_PAYLOAD}")
echo "  Submit response: ${SUBMIT_RESP}"

# Extract job_id (using sed/grep for portable parsing without jq)
JOB_ID=$(echo "${SUBMIT_RESP}" | sed -n 's/.*"job_id"[ ]*:[ ]*"\([^"]*\)".*/\1/p')
if [[ -z "${JOB_ID}" ]]; then
    echo "Error: Failed to extract job_id from submit response!"
    exit 1
fi
echo "  ✓ Job created: ${JOB_ID}"

# 8. Poll job status
echo "Polling /api/jobs/${JOB_ID}..."
JOB_DONE=false
for attempt in {1..20}; do
    POLL_RESP=$(curl -f -s "http://127.0.0.1:${TEST_PORT}/api/jobs/${JOB_ID}")
    echo "  Status check ${attempt}: ${POLL_RESP}"
    if echo "${POLL_RESP}" | grep -q '"status"[ ]*:[ ]*"done"'; then
        JOB_DONE=true
        break
    fi
    sleep 0.1
done

if [[ "${JOB_DONE}" != "true" ]]; then
    echo "Error: Job did not complete in time!"
    exit 1
fi
echo "  ✓ Job completed successfully."

# 9. Verify results
echo "Fetching JSON results..."
RESULT_JSON=$(curl -f -s "http://127.0.0.1:${TEST_PORT}/api/jobs/${JOB_ID}/result?format=json")
echo "${RESULT_JSON}" | grep -q "ecoli_k12_segment"
echo "  ✓ Alignment hits verified in JSON."

echo "Fetching TSV results..."
RESULT_TSV=$(curl -f -s "http://127.0.0.1:${TEST_PORT}/api/jobs/${JOB_ID}/result?format=tsv")
echo "${RESULT_TSV}" | grep -q "ecoli_k12_segment"
echo "  ✓ TSV (outfmt 6) format verified."

echo "Fetching TXT results..."
RESULT_TXT=$(curl -f -s "http://127.0.0.1:${TEST_PORT}/api/jobs/${JOB_ID}/result?format=txt")
echo "${RESULT_TXT}" | grep -q "Query="
echo "  ✓ TXT (outfmt 0) format verified."

echo ""
echo "=== Web Frontend Smoke Test PASSED Successfully! ==="
