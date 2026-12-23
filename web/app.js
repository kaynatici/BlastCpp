/**
 * blastcpp - Web Frontend JavaScript
 * Pure vanilla JavaScript with no external dependencies.
 * Hardened for strict Content Security Policy (no inline styles/scripts, no innerHTML).
 */

document.addEventListener('DOMContentLoaded', () => {
    if (document.getElementById('blast-form')) {
        initIndexPage();
    } else if (document.getElementById('results-view')) {
        initResultsPage();
    }
});

// ----------------------------------------------------
// Utility Helpers
// ----------------------------------------------------

function show(el) {
    if (el) el.classList.remove('d-none');
}

function hide(el) {
    if (el) el.classList.add('d-none');
}

function getScoreColor(bitScore) {
    if (bitScore >= 200) return '#dc2626'; // Red
    if (bitScore >= 80)  return '#c026d3'; // Magenta
    if (bitScore >= 50)  return '#16a34a'; // Green
    if (bitScore >= 40)  return '#2563eb'; // Blue
    return '#475569';                      // Dark Grey/Black (<40)
}

function formatEvalue(ev) {
    if (ev === undefined || ev === null) return '0.0';
    if (ev <= 0) return '0.0';
    if (ev < 1e-4 || ev >= 1e4) {
        return ev.toExponential(2).replace('e+', 'e');
    }
    if (ev < 1.0) {
        return ev.toPrecision(3);
    }
    return ev.toFixed(1);
}

function getStageTurkish(stage) {
    switch (stage) {
        case 'queued':          return 'Kuyrukta Bekleniyor';
        case 'encoding':        return 'Sorgu Kodlanıyor';
        case 'seeding':         return 'K-mer Tohumları Taranıyor';
        case 'ungapped':        return 'Boşluksuz Uzatma (X-drop)';
        case 'gapped':          return 'Bantlı Boşluklu Hizalama';
        case 'stats':           return 'İstatiksel Anlamlılık (E-value) Hesaplanıyor';
        case 'ncbi_queued':     return 'NCBI Kuyruğunda Bekliyor';
        case 'ncbi_running':    return 'NCBI\'da Çalışıyor';
        case 'ncbi_fetching':   return 'NCBI Sonucu İndiriliyor';
        case 'volume_search':  return 'Hacimler Taranıyor';
        case 'batch_search':   return 'Toplu Sorgular Taranıyor';
        case 'complete':        return 'Tamamlandı';
        case 'error':           return 'Hata Oluştu';
        default:                return stage || 'İşleniyor';
    }
}

function countBases(text) {
    let count = 0;
    const lines = text.split('\n');
    for (const line of lines) {
        const trimmed = line.trim();
        if (trimmed.startsWith('>')) continue;
        for (const ch of trimmed) {
            if (/[a-zA-Z]/.test(ch)) count++;
        }
    }
    return count;
}

function isValidNucleotideSequence(text) {
    const lines = text.split('\n');
    for (const line of lines) {
        const trimmed = line.trim();
        if (trimmed.startsWith('>')) continue;
        for (const ch of trimmed) {
            if (/\s/.test(ch)) continue;
            if (!/^[ACGTURYKMSWBDHVNacgturykmswbdhvn]$/.test(ch)) {
                return false;
            }
        }
    }
    return true;
}

// ----------------------------------------------------
// 1. Index Page Logic
// ----------------------------------------------------

function initIndexPage() {
    const form = document.getElementById('blast-form');
    const queryInput = document.getElementById('query-input');
    const queryStats = document.getElementById('query-stats');
    const fileUpload = document.getElementById('file-upload');
    const dbSelect = document.getElementById('db-select');
    const dbDetails = document.getElementById('db-details');
    const btnSample = document.getElementById('btn-sample');
    const btnClear = document.getElementById('btn-clear');
    const btnSubmit = document.getElementById('btn-submit');
    const btnSubmitText = document.getElementById('btn-submit-text') || btnSubmit;
    const errorBanner = document.getElementById('error-banner');
    const errorMsg = document.getElementById('error-message');

    function showError(msg) {
        errorMsg.textContent = msg;
        show(errorBanner);
        window.scrollTo({ top: 0, behavior: 'smooth' });
    }

    function clearError() {
        hide(errorBanner);
        errorMsg.textContent = '';
    }

    const backendSelect = document.getElementById('backend-select');
    const backendDetails = document.getElementById('backend-details');
    let backendsData = [];

    function updateDatabasesDropdown() {
        const selectedBackendName = backendSelect ? backendSelect.value : 'local_engine';
        const backendObj = backendsData.find(b => b.name === selectedBackendName);
        dbSelect.replaceChildren();

        if (!backendObj || !Array.isArray(backendObj.databases) || backendObj.databases.length === 0) {
            const opt = document.createElement('option');
            opt.value = '';
            opt.disabled = true;
            opt.selected = true;
            opt.textContent = 'Yüklü veritabanı bulunamadı';
            dbSelect.appendChild(opt);
            dbDetails.textContent = 'Lütfen hedef dizine veritabanı ekleyiniz.';
            return;
        }

        backendObj.databases.forEach((db, idx) => {
            const opt = document.createElement('option');
            opt.value = db.name;
            const seqInfo = db.sequences ? `${db.sequences.toLocaleString()} dizi, ${db.total_length.toLocaleString()} bp` : (db.size_info || '');
            const kInfo = db.word_size ? `, k=${db.word_size}` : '';
            opt.textContent = `${db.name} (${seqInfo}${kInfo})`;
            if (idx === 0) opt.selected = true;
            dbSelect.appendChild(opt);
        });

        dbDetails.textContent = `${backendObj.databases.length} adet veritabanı yüklendi.`;
    }

    // Load available backends and databases from /api/backends
    fetch('/api/backends')
        .then(res => res.json())
        .then(backends => {
            backendsData = backends;
            if (backendSelect) {
                backendSelect.replaceChildren();
                let firstAvailable = null;

                backends.forEach(b => {
                    const opt = document.createElement('option');
                    opt.value = b.name;
                    opt.textContent = b.display_name + (b.available ? '' : ' (Devre Dışı)');
                    if (!b.available) {
                        opt.disabled = true;
                        opt.title = b.reason || 'Kullanılamıyor';
                    } else if (!firstAvailable) {
                        firstAvailable = b.name;
                    }
                    backendSelect.appendChild(opt);
                });

                if (firstAvailable) {
                    backendSelect.value = firstAvailable;
                }
            }

            updateDatabasesDropdown();
        })
        .catch(err => {
            console.error('Backends fetch error:', err);
            // Fallback to /api/databases
            fetch('/api/databases')
                .then(res => res.json())
                .then(dbs => {
                    dbSelect.replaceChildren();
                    if (!Array.isArray(dbs) || dbs.length === 0) {
                        const opt = document.createElement('option');
                        opt.value = '';
                        opt.disabled = true;
                        opt.selected = true;
                        opt.textContent = 'Yüklü veritabanı bulunamadı';
                        dbSelect.appendChild(opt);
                        dbDetails.textContent = 'Lütfen veri dizinine veritabanı ekleyiniz.';
                        return;
                    }
                    dbs.forEach((db, idx) => {
                        const opt = document.createElement('option');
                        opt.value = db.name;
                        opt.textContent = `${db.name} (${db.sequences ? db.sequences.toLocaleString() : 0} dizi)`;
                        if (idx === 0) opt.selected = true;
                        dbSelect.appendChild(opt);
                    });
                });
        });

    if (backendSelect) {
        backendSelect.addEventListener('change', () => {
            const bObj = backendsData.find(b => b.name === backendSelect.value);
            if (backendDetails && bObj) {
                if (bObj.name === 'local_engine') {
                    backendDetails.textContent = 'blastcpp C++20 temiz oda algoritması seçildi.';
                } else if (bObj.name === 'blastplus') {
                    backendDetails.textContent = 'Yerel NCBI BLAST+ (blastn subprocess) seçildi.';
                } else if (bObj.name === 'ncbi_remote') {
                    backendDetails.textContent = 'NCBI Uzaktan BLAST seçildi. Bu arama NCBI sunucularında çalışır, süre kuyruğa bağlıdır.';
                } else {
                    backendDetails.textContent = bObj.display_name + ' seçildi.';
                }
            }
            updateDatabasesDropdown();
        });
    }

    // Query character counter
    queryInput.addEventListener('input', () => {
        clearError();
        const bases = countBases(queryInput.value);
        queryStats.textContent = `${bases.toLocaleString()} baz girildi (Maksimum 100.000 baz)`;
    });

    // Sample Query button
    btnSample.addEventListener('click', () => {
        clearError();
        const selectedDb = dbSelect.value || '';
        if (selectedDb.includes('lambda')) {
            queryInput.value = `>lambda_phage_sample Enterobacteria phage lambda segment (NC_001416.1)\nGGGCGGCGACCTCGCGGGTTTTCGCTATTTATGAAAATTTTCCGGTTTAAGGCGTTTCCGTTCTTCTTCGTCATAACTTAATGTTTTTATTTAAAATACCCTCTGAAAAGAAAGGAAACGACAGGTGCTGAAAGCGAGCTTTTTGGCCTCTGTCGTTTCCTTTCTCTGTTTTTGTCCGTGGAATGAACAATGGAAGTCAACAAAAAGCAGCTGGCTGACATTTTCGGTGCGAGTATCCGTACCATTCAGAACTGG`;
        } else {
            queryInput.value = `>ecoli_k12_thrA_sample Escherichia coli K-12 thrA gene segment\nAGCTTTTCATTCTGACTGCAACGGGCAATATGTCTCTGTGTGGATTAAAAAAAGAGTGTCTGATAGCAGCTTCTGAACTGGTTACCTGCCGTGAGTAAATTAAAATTTTATTGACTTAGGTCACTAAATACTTTAACCAATATAGGCATAGCGCACAGACAGATAAAAATTACAGAGTACACAACATCCATGAAACGCATTAGCACCACCATTACCACCACCATCACCATTACCACAGGTAACGGTGCGGGCTG`;
        }
        queryInput.dispatchEvent(new Event('input'));
    });

    // Clear button
    btnClear.addEventListener('click', () => {
        clearError();
        queryInput.value = '';
        queryInput.dispatchEvent(new Event('input'));
    });

    // File Upload reader
    fileUpload.addEventListener('change', (e) => {
        clearError();
        const file = e.target.files[0];
        if (!file) return;

        const reader = new FileReader();
        reader.onload = (evt) => {
            queryInput.value = evt.target.result;
            queryInput.dispatchEvent(new Event('input'));
        };
        reader.onerror = () => {
            showError('Dosya okunamadı.');
        };
        reader.readAsText(file);
    });

    // Form Submission
    form.addEventListener('submit', (e) => {
        e.preventDefault();
        clearError();

        const queryText = queryInput.value.trim();
        if (!queryText) {
            showError('Sorgu dizisi boş olamaz. Lütfen bir FASTA veya nükleotid dizisi giriniz.');
            queryInput.focus();
            return;
        }

        if (!isValidNucleotideSequence(queryText)) {
            showError('Geçersiz karakter bulundu. Lütfen yalnızca standart nükleotid (A, C, G, T, U, N) dizisi giriniz.');
            queryInput.focus();
            return;
        }

        const bases = countBases(queryText);
        if (bases > 100000) {
            showError(`Sorgu dizisi çok uzun (${bases.toLocaleString()} baz). Maksimum sınır 100.000 bazdır.`);
            return;
        }

        const selectedDb = dbSelect.value;
        if (!selectedDb) {
            showError('Lütfen arama yapılacak bir hedef veritabanı seçiniz.');
            return;
        }

        // Payload assembly
        const payload = {
            backend: backendSelect ? backendSelect.value : 'local_engine',
            query: queryText,
            db: selectedDb,
            word_size: parseInt(document.getElementById('param-wordsize').value, 10),
            evalue: parseFloat(document.getElementById('param-evalue').value),
            strand: document.getElementById('param-strand').value,
            dust: document.getElementById('param-dust').checked,
            max_target_seqs: parseInt(document.getElementById('param-max-targets').value, 10),
            xdrop: parseInt(document.getElementById('param-xdrop').value, 10),
            band_width: parseInt(document.getElementById('param-bandwidth').value, 10)
        };

        btnSubmit.disabled = true;
        btnSubmitText.textContent = 'Arama Başlatılıyor...';

        fetch('/api/blast', {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify(payload)
        })
        .then(async (res) => {
            const data = await res.json();
            if (!res.ok) {
                throw new Error(data.error || 'Arama başlatılırken bir hata oluştu.');
            }
            return data;
        })
        .then((data) => {
            if (data.job_id) {
                try {
                    sessionStorage.setItem('blast_query_' + data.job_id, queryText);
                    sessionStorage.setItem('blast_last_query', queryText);
                } catch (e) {}
                window.location.href = `results.html?job=${encodeURIComponent(data.job_id)}`;
            } else {
                throw new Error('Sunucudan geçerli bir iş kimliği alınamadı.');
            }
        })
        .catch((err) => {
            showError(err.message);
            btnSubmit.disabled = false;
            btnSubmitText.textContent = 'BLAST Arama Yap';
        });
    });
}

// ----------------------------------------------------
// 2. Results Page Logic
// ----------------------------------------------------

let currentResultsData = null;
let currentSortCol = 'evalue';
let currentSortAsc = true;

function initResultsPage() {
    const urlParams = new URLSearchParams(window.location.search);
    const jobId = urlParams.get('job');

    const loadingCard = document.getElementById('loading-card');
    const errorCard = document.getElementById('error-card');
    const errorCardMsg = document.getElementById('error-card-msg');
    const resultsView = document.getElementById('results-view');
    const progressBar = document.getElementById('progress-bar');
    const stageText = document.getElementById('stage-text');
    const percentText = document.getElementById('percent-text');
    const jobMetaText = document.getElementById('job-meta-text');

    if (!jobId) {
        hide(loadingCard);
        errorCardMsg.textContent = 'Geçersiz veya eksik iş kimliği (Job ID).';
        show(errorCard);
        return;
    }

    jobMetaText.textContent = `İş Kimliği: ${jobId}`;

    // Set download URLs
    document.getElementById('btn-download-tsv').href = `/api/jobs/${encodeURIComponent(jobId)}/result?format=tsv`;
    document.getElementById('btn-download-json').href = `/api/jobs/${encodeURIComponent(jobId)}/result?format=json`;
    document.getElementById('btn-download-txt').href = `/api/jobs/${encodeURIComponent(jobId)}/result?format=txt`;

    let pollInterval = null;
    let rtoeDismissed = false;

    const btnCancel = document.getElementById('btn-cancel-job');
    const btnRtoeCancel = document.getElementById('btn-rtoe-cancel');
    const btnRtoeContinue = document.getElementById('btn-rtoe-continue');
    const rtoeWarningAlert = document.getElementById('rtoe-warning-alert');
    const rtoeWarningMsg = document.getElementById('rtoe-warning-msg');

    function cancelJobAction() {
        if (btnCancel) btnCancel.disabled = true;
        if (btnRtoeCancel) btnRtoeCancel.disabled = true;
        fetch(`/api/jobs/${encodeURIComponent(jobId)}/cancel`, { method: 'POST' })
            .then(res => {
                // 409: the job finished before it could be cancelled; keep
                // polling so its results are shown instead of a cancel notice.
                if (res.status === 409) {
                    if (btnCancel) btnCancel.disabled = false;
                    if (btnRtoeCancel) btnRtoeCancel.disabled = false;
                    return null;
                }
                return res.json();
            })
            .then(body => {
                if (body === null) return;
                clearInterval(pollInterval);
                hide(loadingCard);
                errorCardMsg.textContent = 'Arama işlemi kullanıcı tarafından iptal edildi.';
                show(errorCard);
            })
            .catch(() => {
                clearInterval(pollInterval);
                hide(loadingCard);
                errorCardMsg.textContent = 'Arama işlemi iptal edildi.';
                show(errorCard);
            });
    }

    if (btnCancel) btnCancel.addEventListener('click', cancelJobAction);
    if (btnRtoeCancel) btnRtoeCancel.addEventListener('click', cancelJobAction);
    if (btnRtoeContinue) {
        btnRtoeContinue.addEventListener('click', () => {
            rtoeDismissed = true;
            if (rtoeWarningAlert) hide(rtoeWarningAlert);
        });
    }

    function pollJob() {
        fetch(`/api/jobs/${encodeURIComponent(jobId)}`)
            .then(res => {
                if (!res.ok) {
                    throw new Error('İş durumu alınamadı (HTTP ' + res.status + ')');
                }
                return res.json();
            })
            .then(job => {
                const progress = job.progress || 0;
                progressBar.style.width = `${progress}%`;
                percentText.textContent = `${progress}%`;
                stageText.textContent = `Aşama: ${getStageTurkish(job.stage)}`;

                const ncbiInfoBox = document.getElementById('ncbi-info-box');
                if (ncbiInfoBox) {
                    if (job.rid) {
                        show(ncbiInfoBox);
                        const ridEl = document.getElementById('ncbi-rid');
                        const linkEl = document.getElementById('ncbi-link');
                        const rtoeEl = document.getElementById('ncbi-rtoe');
                        const rtoeBox = document.getElementById('ncbi-rtoe-box');
                        if (ridEl) ridEl.textContent = job.rid;
                        if (linkEl) linkEl.href = job.web_url || `https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&RID=${encodeURIComponent(job.rid)}`;
                        if (rtoeEl && job.rtoe) {
                            let durStr = `${job.rtoe} sn`;
                            if (job.rtoe >= 3600) durStr = `~${(job.rtoe / 3600).toFixed(1).replace('.', ',')} saat (${job.rtoe} sn)`;
                            else if (job.rtoe >= 60) durStr = `~${Math.round(job.rtoe / 60)} dakika (${job.rtoe} sn)`;
                            rtoeEl.textContent = durStr;
                            if (rtoeBox) show(rtoeBox);
                        } else if (rtoeBox) {
                            hide(rtoeBox);
                        }
                    } else {
                        hide(ncbiInfoBox);
                    }
                }

                // RTOE Warning banner if queue wait is long (> 10 min, i.e., 600s)
                if (job.rtoe && job.rtoe > 600 && !rtoeDismissed) {
                    if (rtoeWarningAlert) {
                        show(rtoeWarningAlert);
                        let durStr = '';
                        if (job.rtoe >= 3600) {
                            durStr = `~${(job.rtoe / 3600).toFixed(1).replace('.', ',')} saat`;
                        } else {
                            durStr = `~${Math.round(job.rtoe / 60)} dakika`;
                        }
                        if (rtoeWarningMsg) {
                            rtoeWarningMsg.textContent = `NCBI yoğun, tahmini bekleme süresi ${durStr} (${job.rtoe} sn). Beklemek ister misiniz?`;
                        }
                    }
                }

                if (job.status === 'done') {
                    clearInterval(pollInterval);
                    loadFinalResults(jobId);
                } else if (job.status === 'error') {
                    clearInterval(pollInterval);
                    hide(loadingCard);
                    if (job.stage === 'İptal edildi') {
                        errorCardMsg.textContent = 'Arama işlemi kullanıcı tarafından iptal edildi.';
                    } else {
                        errorCardMsg.textContent = 'Hizalama hesaplanırken hata oluştu: ' + (job.error || 'Bilinmeyen hata');
                    }
                    show(errorCard);
                }
            })
            .catch(err => {
                clearInterval(pollInterval);
                hide(loadingCard);
                errorCardMsg.textContent = 'Bağlantı hatası: ' + err.message;
                show(errorCard);
            });
    }

    pollJob();
    pollInterval = setInterval(pollJob, 1000);
}

function loadFinalResults(jobId) {
    fetch(`/api/jobs/${encodeURIComponent(jobId)}/result?format=json`)
        .then(res => {
            if (!res.ok) throw new Error('Sonuçlar alınamadı.');
            return res.json();
        })
        .then(data => {
            currentResultsData = data;
            hide(document.getElementById('loading-card'));
            show(document.getElementById('results-view'));

            renderSummary(data);
            renderGraphicSummary(data);
            renderHitsTable(data);
            renderAlignments(data);
        })
        .catch(err => {
            hide(document.getElementById('loading-card'));
            document.getElementById('error-card-msg').textContent = 'Sonuç ayrıştırma hatası: ' + err.message;
            show(document.getElementById('error-card'));
        });
}

function renderSummary(data) {
    const q = (data.queries && data.queries.length > 0) ? data.queries[0] : null;
    if (!q) return;

    document.getElementById('summary-query-id').textContent = `${q.query_id} ${q.query_description || ''}`;
    document.getElementById('summary-query-len').textContent = `${q.query_length.toLocaleString()} bp`;
    
    const dbInfo = data.database || {};
    const dbName = dbInfo.name ? `${dbInfo.name} ` : '';
    const seqStr = dbInfo.num_sequences ? `${(dbInfo.num_sequences || 0).toLocaleString()} dizi (${(dbInfo.total_length || 0).toLocaleString()} bp)` : (dbInfo.name || '-');
    document.getElementById('summary-db-name').textContent = dbName ? `${dbName}(${seqStr})` : seqStr;
    
    const engineElem = document.getElementById('summary-engine');
    let engName = 'Kendi Motorum (blastcpp)';
    let badgeClass = 'badge-primary';
    if (data.backend === 'blastplus') {
        engName = 'Yerel BLAST+ (blastn)';
        badgeClass = 'badge-success';
    } else if (data.backend === 'ncbi_remote') {
        engName = 'NCBI Remote (URL API)';
        badgeClass = 'badge-warning';
    } else if (data.backend && data.backend !== 'local_engine') {
        engName = data.backend;
    }
    if (engineElem) {
        const span = document.createElement('span');
        span.className = `badge ${badgeClass}`;
        span.textContent = engName;
        engineElem.replaceChildren(span);
    }

    const hitCount = q.hits ? q.hits.length : 0;
    document.getElementById('summary-hit-count').textContent = hitCount.toLocaleString();

    // Footnote attribution
    const footnoteText = document.getElementById('footnote-text');
    if (footnoteText) {
        if (data.backend === 'blastplus' || data.backend === 'ncbi_remote') {
            footnoteText.textContent = 'Bu sonuç NCBI BLAST algoritması ile üretilmiştir.';
        } else {
            footnoteText.textContent = 'Bu sonuç kendi motorumuzla üretilmiştir.';
        }
    }

    // Parameters display
    if (data.params) {
        const kEl = document.getElementById('param-k');
        const evEl = document.getElementById('param-evalue');
        const scEl = document.getElementById('param-scores');
        const gapEl = document.getElementById('param-gap');
        const dustEl = document.getElementById('param-dust');
        if (kEl) kEl.textContent = data.params.word_size || '-';
        if (evEl) evEl.textContent = formatEvalue(data.params.evalue_threshold);
        if (scEl && data.params.scoring) scEl.textContent = `+${data.params.scoring.match} / -${Math.abs(data.params.scoring.mismatch)}`;
        if (gapEl && data.params.scoring) gapEl.textContent = `Açma ${data.params.scoring.gap_open}, Uzatma ${data.params.scoring.gap_extend}`;
        if (dustEl) dustEl.textContent = data.params.dust ? 'Açık' : 'Kapalı';
    }

    // Setup Karşılaştır button
    try {
        setupCompareModal(data);
    } catch (e) {
        console.warn('setupCompareModal error:', e);
    }
}

// ----------------------------------------------------
// 3. Graphic Summary (SVG)
// ----------------------------------------------------

function renderGraphicSummary(data) {
    const container = document.getElementById('svg-container');
    container.replaceChildren();

    const q = (data.queries && data.queries.length > 0) ? data.queries[0] : null;
    if (!q || !q.hits || q.hits.length === 0) {
        const p = document.createElement('p');
        p.className = 'empty-msg';
        p.textContent = 'Eşleşen dizi bulunamadı.';
        container.appendChild(p);
        return;
    }

    const qLen = q.query_length || 1;
    const svgWidth = 900;
    const margin = { top: 35, right: 30, bottom: 20, left: 30 };
    const innerWidth = svgWidth - margin.left - margin.right;

    // Collect all HSPs for graphical tracks
    const allHspItems = [];
    q.hits.forEach((hit, hitIdx) => {
        (hit.hsps || []).forEach((hsp) => {
            allHspItems.push({
                hitIdx,
                subjId: hit.subject_id,
                subjDesc: hit.subject_description,
                score: hsp.score,
                bitScore: hsp.bit_score,
                evalue: hsp.evalue,
                pident: hsp.percent_identity,
                qStart: hsp.query_start,
                qEnd: hsp.query_end,
                strand: hsp.strand
            });
        });
    });

    const rowHeight = 14;
    const rowGap = 6;
    const totalRows = Math.min(allHspItems.length, 50); // display top 50 HSPs visually
    const svgHeight = margin.top + (totalRows * (rowHeight + rowGap)) + margin.bottom;

    const svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
    svg.setAttribute('viewBox', `0 0 ${svgWidth} ${svgHeight}`);
    svg.setAttribute('class', 'hit-graphic');

    // 1. Draw Query Coordinate Ruler
    const rulerGroup = document.createElementNS('http://www.w3.org/2000/svg', 'g');
    rulerGroup.setAttribute('transform', `translate(${margin.left}, 15)`);

    // Query Base Bar
    const qBar = document.createElementNS('http://www.w3.org/2000/svg', 'rect');
    qBar.setAttribute('x', '0');
    qBar.setAttribute('y', '0');
    qBar.setAttribute('width', innerWidth);
    qBar.setAttribute('height', '10');
    qBar.setAttribute('fill', '#94a3b8');
    qBar.setAttribute('rx', '2');
    rulerGroup.appendChild(qBar);

    // Ruler Ticks
    const numTicks = 5;
    for (let i = 0; i <= numTicks; ++i) {
        const frac = i / numTicks;
        const tickPos = frac * innerWidth;
        const coordVal = Math.round(1 + frac * (qLen - 1));

        const tickLine = document.createElementNS('http://www.w3.org/2000/svg', 'line');
        tickLine.setAttribute('x1', tickPos);
        tickLine.setAttribute('y1', '10');
        tickLine.setAttribute('x2', tickPos);
        tickLine.setAttribute('y2', '16');
        tickLine.setAttribute('stroke', '#64748b');
        tickLine.setAttribute('stroke-width', '1');
        rulerGroup.appendChild(tickLine);

        const tickText = document.createElementNS('http://www.w3.org/2000/svg', 'text');
        tickText.setAttribute('x', tickPos);
        tickText.setAttribute('y', '26');
        tickText.setAttribute('font-size', '10');
        tickText.setAttribute('fill', '#475569');
        tickText.setAttribute('text-anchor', (i === 0) ? 'start' : (i === numTicks) ? 'end' : 'middle');
        tickText.textContent = `${coordVal.toLocaleString()} bp`;
        rulerGroup.appendChild(tickText);
    }
    svg.appendChild(rulerGroup);

    // 2. Draw Hit Bars
    const hitsGroup = document.createElementNS('http://www.w3.org/2000/svg', 'g');
    hitsGroup.setAttribute('transform', `translate(${margin.left}, ${margin.top})`);

    allHspItems.slice(0, totalRows).forEach((item, idx) => {
        const y = idx * (rowHeight + rowGap);
        const xStart = ((item.qStart - 1) / qLen) * innerWidth;
        const xEnd = (item.qEnd / qLen) * innerWidth;
        const barWidth = Math.max(3, xEnd - xStart);
        const color = getScoreColor(item.bitScore);

        const rect = document.createElementNS('http://www.w3.org/2000/svg', 'rect');
        rect.setAttribute('x', xStart);
        rect.setAttribute('y', y);
        rect.setAttribute('width', barWidth);
        rect.setAttribute('height', rowHeight);
        rect.setAttribute('fill', color);
        rect.setAttribute('rx', '2');
        rect.setAttribute('class', 'hit-bar');

        const title = document.createElementNS('http://www.w3.org/2000/svg', 'title');
        title.textContent = `${item.subjId}\nBit Skoru: ${item.bitScore.toFixed(1)} | E-value: ${formatEvalue(item.evalue)}\nSorgu: ${item.qStart}..${item.qEnd} (%${item.pident.toFixed(1)} Kimlik, ${item.strand})`;
        rect.appendChild(title);

        rect.addEventListener('click', () => {
            const el = document.getElementById(`hit-${item.hitIdx}`);
            if (el) {
                el.scrollIntoView({ behavior: 'smooth', block: 'start' });
            }
        });

        hitsGroup.appendChild(rect);
    });

    svg.appendChild(hitsGroup);
    container.appendChild(svg);
}

// ----------------------------------------------------
// 4. Descriptions Table
// ----------------------------------------------------

function renderHitsTable(data) {
    const tbody = document.getElementById('hits-tbody');
    tbody.replaceChildren();

    const q = (data.queries && data.queries.length > 0) ? data.queries[0] : null;
    if (!q || !q.hits || q.hits.length === 0) {
        const tr = document.createElement('tr');
        const td = document.createElement('td');
        td.colSpan = 8;
        td.className = 'empty-table-cell';
        td.textContent = 'Eşleşen hedef dizi bulunamadı.';
        tr.appendChild(td);
        tbody.appendChild(tr);
        return;
    }

    // Sort hits
    const sortedHits = [...q.hits].sort((a, b) => {
        let valA, valB;
        switch (currentSortCol) {
            case 'id':
                valA = a.subject_id; valB = b.subject_id;
                return currentSortAsc ? valA.localeCompare(valB) : valB.localeCompare(valA);
            case 'desc':
                valA = a.subject_description || ''; valB = b.subject_description || '';
                return currentSortAsc ? valA.localeCompare(valB) : valB.localeCompare(valA);
            case 'max_score':
                valA = a.max_score; valB = b.max_score;
                break;
            case 'total_score':
                valA = a.total_score; valB = b.total_score;
                break;
            case 'cover':
                valA = a.query_coverage; valB = b.query_coverage;
                break;
            case 'pident':
                valA = a.percent_identity; valB = b.percent_identity;
                break;
            case 'evalue':
            default:
                valA = a.lowest_evalue; valB = b.lowest_evalue;
                break;
        }
        return currentSortAsc ? (valA - valB) : (valB - valA);
    });

    sortedHits.forEach((hit) => {
        const hitIdx = q.hits.indexOf(hit);
        const tr = document.createElement('tr');

        // Column 1: ID
        const tdId = document.createElement('td');
        const aId = document.createElement('a');
        aId.href = `#hit-${hitIdx}`;
        const strongId = document.createElement('strong');
        strongId.textContent = hit.subject_id;
        aId.appendChild(strongId);
        tdId.appendChild(aId);

        // Column 2: Description
        const tdDesc = document.createElement('td');
        tdDesc.className = 'table-desc-cell';
        tdDesc.title = hit.subject_description || '';
        tdDesc.textContent = hit.subject_description || '-';

        // Column 3: Max Score
        const tdMax = document.createElement('td');
        tdMax.textContent = hit.max_score;

        // Column 4: Total Score
        const tdTot = document.createElement('td');
        tdTot.textContent = hit.total_score;

        // Column 5: Coverage
        const tdCov = document.createElement('td');
        tdCov.textContent = `${hit.query_coverage.toFixed(1)}%`;

        // Column 6: E-value
        const tdEval = document.createElement('td');
        const strongEval = document.createElement('strong');
        strongEval.textContent = formatEvalue(hit.lowest_evalue);
        tdEval.appendChild(strongEval);

        // Column 7: % Identity
        const tdPid = document.createElement('td');
        tdPid.textContent = `${hit.percent_identity.toFixed(2)}%`;

        // Column 8: View Button
        const tdView = document.createElement('td');
        const aView = document.createElement('a');
        aView.href = `#hit-${hitIdx}`;
        aView.className = 'btn btn-secondary btn-sm';
        aView.textContent = 'Görüntüle';
        tdView.appendChild(aView);

        tr.append(tdId, tdDesc, tdMax, tdTot, tdCov, tdEval, tdPid, tdView);
        tbody.appendChild(tr);
    });

    // Setup table sorting listeners
    document.querySelectorAll('#hits-table th[data-sort]').forEach(th => {
        th.onclick = () => {
            const col = th.getAttribute('data-sort');
            if (currentSortCol === col) {
                currentSortAsc = !currentSortAsc;
            } else {
                currentSortCol = col;
                currentSortAsc = (col === 'evalue');
            }
            renderHitsTable(data);
        };
    });
}

// ----------------------------------------------------
// 5. Pairwise Alignments Renderer
// ----------------------------------------------------

function renderAlignments(data) {
    const container = document.getElementById('alignments-container');
    container.replaceChildren();

    const q = (data.queries && data.queries.length > 0) ? data.queries[0] : null;
    if (!q || !q.hits || q.hits.length === 0) {
        const p = document.createElement('p');
        p.className = 'empty-msg';
        p.textContent = 'Hizalama bulunamadı.';
        container.appendChild(p);
        return;
    }

    q.hits.forEach((hit, hitIdx) => {
        const block = document.createElement('div');
        block.className = 'alignment-block';
        block.id = `hit-${hitIdx}`;

        const header = document.createElement('div');
        header.className = 'alignment-header';

        const idDiv = document.createElement('div');
        idDiv.className = 'alignment-subject-id';
        idDiv.textContent = `> ${hit.subject_id}`;

        const descDiv = document.createElement('div');
        descDiv.className = 'alignment-subject-desc';
        descDiv.textContent = `${hit.subject_description || ''} • Uzunluk = ${(hit.subject_length || 0).toLocaleString()} bp`;

        header.append(idDiv, descDiv);
        block.appendChild(header);

        (hit.hsps || []).forEach((hsp, hspIdx) => {
            const hspEl = document.createElement('div');
            hspEl.className = 'mb-4';

            const alignLen = hsp.query_seq ? hsp.query_seq.length : (hsp.query_end - hsp.query_start + 1);
            const pident = (alignLen > 0) ? ((hsp.identities * 100.0) / alignLen) : 0;
            const gapPct = (alignLen > 0) ? ((hsp.gaps * 100.0) / alignLen) : 0;

            const stats = document.createElement('div');
            stats.className = 'hsp-stats-grid';

            const makeStat = (prefix, val, suffix = '') => {
                const item = document.createElement('div');
                item.className = 'hsp-stat';
                item.append(document.createTextNode(`${prefix} `));
                const st = document.createElement('strong');
                st.textContent = val;
                item.appendChild(st);
                if (suffix) item.append(document.createTextNode(suffix));
                return item;
            };

            stats.append(
                makeStat('HSP', `#${hspIdx + 1}`),
                makeStat('Skor =', `${hsp.bit_score.toFixed(1)} bits`, ` (${hsp.score})`),
                makeStat('Expect =', formatEvalue(hsp.evalue)),
                makeStat('Kimlik =', `${hsp.identities}/${alignLen} (${pident.toFixed(1)}%)`),
                makeStat('Boşluklar =', `${hsp.gaps}/${alignLen} (${gapPct.toFixed(1)}%)`),
                makeStat('İplikçik =', hsp.strand)
            );
            hspEl.appendChild(stats);

            // Monospace alignment rows (60 columns each)
            if (hsp.query_seq && hsp.subj_seq && hsp.midline) {
                const codeDiv = document.createElement('div');
                codeDiv.className = 'alignment-code';
                codeDiv.appendChild(formatPairwiseAlignmentNode(hsp));
                hspEl.appendChild(codeDiv);
            }

            block.appendChild(hspEl);
        });

        container.appendChild(block);
    });
}

function formatPairwiseAlignmentNode(hsp) {
    const qSeq = hsp.query_seq;
    const sSeq = hsp.subj_seq;
    const mSeq = hsp.midline;
    const alignLen = qSeq.length;

    let qCurr = hsp.query_start;
    let sCurr = hsp.subj_start;
    const isPlus = (hsp.strand === 'Plus/Plus' || hsp.strand === 'Plus');

    const fragment = document.createDocumentFragment();
    const blockSize = 60;

    for (let offset = 0; offset < alignLen; offset += blockSize) {
        const chunkLen = Math.min(blockSize, alignLen - offset);
        const qChunk = qSeq.substr(offset, chunkLen);
        const sChunk = sSeq.substr(offset, chunkLen);
        const mChunk = mSeq.substr(offset, chunkLen);

        let qBases = 0;
        let sBases = 0;
        for (let i = 0; i < chunkLen; ++i) {
            if (qChunk[i] !== '-') qBases++;
            if (sChunk[i] !== '-') sBases++;
        }

        const qStart = qCurr;
        const qEnd = (qBases > 0) ? (qCurr + qBases - 1) : qCurr;

        let sStart = sCurr;
        let sEnd = sCurr;
        if (isPlus) {
            sEnd = (sBases > 0) ? (sCurr + sBases - 1) : sCurr;
            sCurr = (sBases > 0) ? (sEnd + 1) : sCurr;
        } else {
            sEnd = (sBases > 0) ? (sCurr - sBases + 1) : sCurr;
            sCurr = (sBases > 0) ? (sEnd - 1) : sCurr;
        }
        qCurr = (qBases > 0) ? (qEnd + 1) : qCurr;

        const qLabel = 'Query'.padEnd(6, ' ');
        const sLabel = 'Sbjct'.padEnd(6, ' ');
        const qStartStr = String(qStart).padStart(6, ' ');
        const sStartStr = String(sStart).padStart(6, ' ');

        // 1. Query line
        fragment.appendChild(document.createTextNode(`${qLabel}  ${qStartStr}  `));
        appendHighlightedSequence(fragment, qChunk);
        fragment.appendChild(document.createTextNode(`  ${qEnd}\n`));

        // 2. Midline
        fragment.appendChild(document.createTextNode(`${' '.repeat(16)}${mChunk}\n`));

        // 3. Sbjct line
        fragment.appendChild(document.createTextNode(`${sLabel}  ${sStartStr}  `));
        appendHighlightedSequence(fragment, sChunk);
        fragment.appendChild(document.createTextNode(`  ${sEnd}\n\n`));
    }

    return fragment;
}

function appendHighlightedSequence(parent, seq) {
    let textBuf = '';
    for (let i = 0; i < seq.length; ++i) {
        const ch = seq[i];
        if (ch === '-') {
            if (textBuf.length > 0) {
                parent.appendChild(document.createTextNode(textBuf));
                textBuf = '';
            }
            const span = document.createElement('span');
            span.className = 'align-gap';
            span.textContent = '-';
            parent.appendChild(span);
        } else {
            textBuf += ch;
        }
    }
    if (textBuf.length > 0) {
        parent.appendChild(document.createTextNode(textBuf));
    }
}

// ----------------------------------------------------
// 6. Compare Backends (Karşılaştır) Feature
// ----------------------------------------------------

function setupCompareModal(currentData) {
    const btnCompare = document.getElementById('btn-compare');
    const modal = document.getElementById('compare-modal');
    const btnClose = document.getElementById('btn-close-compare');
    const btnCancelModal = document.getElementById('btn-cancel-compare-modal');
    const backendSelect = document.getElementById('compare-backend-select');
    const ncbiWarn = document.getElementById('compare-ncbi-warning');
    const btnStartCompare = document.getElementById('btn-start-compare');
    const selectStep = document.getElementById('compare-select-step');
    const runningStep = document.getElementById('compare-running-step');
    const resultsStep = document.getElementById('compare-results-step');

    if (!btnCompare || !modal) return;

    btnCompare.onclick = () => {
        show(selectStep);
        hide(runningStep);
        hide(resultsStep);
        show(modal);

        // Fetch backends
        fetch('/api/backends')
            .then(res => res.json())
            .then(backends => {
                backendSelect.replaceChildren();
                const currentBackend = currentData.backend || 'local_engine';
                let hasOption = false;

                backends.forEach(b => {
                    if (b.name !== currentBackend && b.available) {
                        const opt = document.createElement('option');
                        opt.value = b.name;
                        opt.textContent = `${b.display_name} (${b.name})`;
                        backendSelect.appendChild(opt);
                        hasOption = true;
                    }
                });

                if (!hasOption) {
                    const opt = document.createElement('option');
                    opt.value = '';
                    opt.textContent = 'Karşılaştırılabilecek başka aktif motor bulunamadı.';
                    backendSelect.appendChild(opt);
                    btnStartCompare.disabled = true;
                } else {
                    btnStartCompare.disabled = false;
                }

                updateNcbiWarning();
            })
            .catch(() => {
                backendSelect.replaceChildren();
                const opt = document.createElement('option');
                opt.value = '';
                opt.textContent = 'Motor listesi alınamadı';
                backendSelect.appendChild(opt);
                btnStartCompare.disabled = true;
            });
    };

    function closeModal() {
        hide(modal);
    }

    if (btnClose) btnClose.onclick = closeModal;
    if (btnCancelModal) btnCancelModal.onclick = closeModal;

    function updateNcbiWarning() {
        if (backendSelect && backendSelect.value === 'ncbi_remote') {
            if (ncbiWarn) show(ncbiWarn);
        } else {
            if (ncbiWarn) hide(ncbiWarn);
        }
    }

    if (backendSelect) {
        backendSelect.onchange = updateNcbiWarning;
    }

    if (btnStartCompare) {
        btnStartCompare.onclick = () => {
            const targetBackend = backendSelect.value;
            if (!targetBackend) return;

            hide(selectStep);
            show(runningStep);

            const queryObj = currentData.queries && currentData.queries.length > 0 ? currentData.queries[0] : null;
            if (!queryObj) {
                alert('Sorgu verisi bulunamadı.');
                closeModal();
                return;
            }

            // Retrieve query sequence from sessionStorage if available
            const urlParams = new URLSearchParams(window.location.search);
            const currentJobId = urlParams.get('job');
            let savedQuery = '';
            try {
                savedQuery = (currentJobId && sessionStorage.getItem('blast_query_' + currentJobId)) ||
                             sessionStorage.getItem('blast_last_query') || '';
            } catch (e) {}
            if (!savedQuery && queryObj && queryObj.query_sequence) {
                savedQuery = queryObj.query_sequence;
            }

            if (!savedQuery) {
                savedQuery = prompt('Karşılaştırma için lütfen sorgu dizinizi (FASTA veya nükleotid dizisi) giriniz:');
                if (!savedQuery || !savedQuery.trim()) {
                    hide(runningStep);
                    show(selectStep);
                    return;
                }
            }

            // Prepare POST /api/blast payload
            const payload = {
                query: savedQuery.trim().startsWith('>') ? savedQuery.trim() : `>${queryObj.query_id}\n${savedQuery.trim()}`,
                db: currentData.database ? currentData.database.name : 'lambda_phage',
                backend: targetBackend
            };
            if (currentData.params) {
                if (currentData.params.word_size) payload.word_size = currentData.params.word_size;
                if (currentData.params.evalue_threshold) payload.evalue = currentData.params.evalue_threshold;
                if (currentData.params.max_target_seqs) payload.max_target_seqs = currentData.params.max_target_seqs;
            }

            fetch('/api/blast', {
                method: 'POST',
                headers: { 'Content-Type': 'application/json' },
                body: JSON.stringify(payload)
            })
            .then(res => res.json())
            .then(submitRes => {
                if (submitRes.error) throw new Error(submitRes.error);
                pollCompareJob(submitRes.job_id, currentData, targetBackend);
            })
            .catch(err => {
                hide(runningStep);
                show(selectStep);
                alert('Karşılaştırma başlatılamadı: ' + err.message);
            });
        };
    }
}

function pollCompareJob(jobId, baseData, targetBackend) {
    const runningStep = document.getElementById('compare-running-step');
    const resultsStep = document.getElementById('compare-results-step');
    const progressBar = document.getElementById('compare-progress-bar');
    const stageText = document.getElementById('compare-stage-text');

    let pollInterval = setInterval(() => {
        fetch(`/api/jobs/${encodeURIComponent(jobId)}`)
            .then(res => res.json())
            .then(job => {
                if (progressBar) progressBar.style.width = `${job.progress || 0}%`;
                if (stageText) stageText.textContent = `Aşama: ${getStageTurkish(job.stage)} (%${job.progress || 0})`;

                if (job.status === 'done') {
                    clearInterval(pollInterval);
                    fetch(`/api/jobs/${encodeURIComponent(jobId)}/result?format=json`)
                        .then(r => r.json())
                        .then(newData => {
                            hide(runningStep);
                            show(resultsStep);
                            renderComparisonResults(baseData, newData, targetBackend);
                        });
                } else if (job.status === 'error') {
                    clearInterval(pollInterval);
                    hide(runningStep);
                    alert('Karşılaştırma hatası: ' + (job.error || 'Bilinmeyen hata'));
                }
            })
            .catch(err => {
                clearInterval(pollInterval);
                hide(runningStep);
                alert('Bağlantı hatası: ' + err.message);
            });
    }, 1000);
}

function renderComparisonResults(dataA, dataB, backendBName) {
    const metricsContainer = document.getElementById('compare-summary-metrics');
    const tbody = document.getElementById('compare-tbody');
    const thA = document.getElementById('th-backend-a');
    const thB = document.getElementById('th-backend-b');

    const nameA = dataA.backend || 'local_engine';
    if (thA) thA.textContent = `${nameA} (Mevcut)`;
    if (thB) thB.textContent = backendBName;

    const hitsA = (dataA.queries && dataA.queries.length > 0 && dataA.queries[0].hits) ? dataA.queries[0].hits : [];
    const hitsB = (dataB.queries && dataB.queries.length > 0 && dataB.queries[0].hits) ? dataB.queries[0].hits : [];

    const mapA = new Map();
    const mapB = new Map();
    hitsA.forEach(h => mapA.set(h.subject_id, h));
    hitsB.forEach(h => mapB.set(h.subject_id, h));

    const allSubjectIds = new Set([...mapA.keys(), ...mapB.keys()]);
    let mutualCount = 0;
    let onlyACount = 0;
    let onlyBCount = 0;
    let totalScoreRatio = 0;
    let totalIdentDiff = 0;

    tbody.replaceChildren();

    allSubjectIds.forEach(subId => {
        const hA = mapA.get(subId);
        const hB = mapB.get(subId);

        const tr = document.createElement('tr');
        let badgeText = '';
        let badgeClass = 'badge';
        let scoreRatioStr = '-';
        let identDiffStr = '-';

        if (hA && hB) {
            mutualCount++;
            badgeClass = 'badge badge-success';
            badgeText = 'Ortak Eşleşme';
            const ratio = (hB.best_bit_score > 0) ? (hA.best_bit_score / hB.best_bit_score) : 1.0;
            totalScoreRatio += ratio;
            scoreRatioStr = ratio.toFixed(3);
            const idDiff = Math.abs(hA.percent_identity - hB.percent_identity);
            totalIdentDiff += idDiff;
            identDiffStr = idDiff.toFixed(2) + '%';
        } else if (hA) {
            onlyACount++;
            badgeClass = 'badge badge-primary';
            badgeText = `Yalnızca ${nameA}`;
        } else {
            onlyBCount++;
            badgeClass = 'badge badge-warning';
            badgeText = `Yalnızca ${backendBName}`;
        }

        const scoreA = hA ? `${hA.best_bit_score.toFixed(1)} bit (E: ${formatEvalue(hA.lowest_evalue)})` : '-';
        const scoreB = hB ? `${hB.best_bit_score.toFixed(1)} bit (E: ${formatEvalue(hB.lowest_evalue)})` : '-';

        const tdSub = document.createElement('td');
        tdSub.className = 'align-mono';
        tdSub.textContent = subId;

        const tdScoreA = document.createElement('td');
        tdScoreA.textContent = scoreA;

        const tdScoreB = document.createElement('td');
        tdScoreB.textContent = scoreB;

        const tdBadge = document.createElement('td');
        const badgeSpan = document.createElement('span');
        badgeSpan.className = badgeClass;
        badgeSpan.textContent = badgeText;
        tdBadge.appendChild(badgeSpan);

        const tdIdent = document.createElement('td');
        tdIdent.textContent = identDiffStr;

        const tdRatio = document.createElement('td');
        tdRatio.textContent = scoreRatioStr;

        tr.append(tdSub, tdScoreA, tdScoreB, tdBadge, tdIdent, tdRatio);
        tbody.appendChild(tr);
    });

    const unionCount = allSubjectIds.size;
    const jaccard = unionCount > 0 ? (mutualCount / unionCount) : 1.0;
    const avgScoreRatio = mutualCount > 0 ? (totalScoreRatio / mutualCount).toFixed(3) : '-';
    const avgIdentDiff = mutualCount > 0 ? (totalIdentDiff / mutualCount).toFixed(2) + '%' : '-';

    metricsContainer.replaceChildren();
    const createMetricCard = (title, val, colorClass = '') => {
        const card = document.createElement('div');
        card.className = 'card p-3';
        const t = document.createElement('div');
        t.className = 'metric-card-title';
        t.textContent = title;
        const v = document.createElement('div');
        v.className = ('metric-card-val ' + colorClass).trim();
        v.textContent = val;
        card.append(t, v);
        return card;
    };

    metricsContainer.append(
        createMetricCard('Jaccard Benzerliği', `${(jaccard * 100).toFixed(1)}%`, 'metric-green'),
        createMetricCard('Ortak Eşleşme', `${mutualCount} / ${unionCount}`, 'metric-blue'),
        createMetricCard('Ortalama Skor Oranı', avgScoreRatio),
        createMetricCard('Ortalama % Kimlik Farkı', avgIdentDiff)
    );
}
