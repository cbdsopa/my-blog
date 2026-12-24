const resList = document.getElementById('searchResults');
const sInput = document.getElementById('searchInput');
const searchBox = document.getElementById('searchbox');

let docs = [];
let firstResult = null;
let lastResult = null;

const debounce = (fn, delay) => {
    let timeout;
    return (...args) => {
        clearTimeout(timeout);
        timeout = window.setTimeout(() => fn(...args), delay);
    };
};

const escapeHtml = (str) =>
    String(str)
        .replace(/&/g, '&amp;')
        .replace(/</g, '&lt;')
        .replace(/>/g, '&gt;')
        .replace(/"/g, '&quot;')
        .replace(/'/g, '&#39;');

const reset = () => {
    firstResult = null;
    lastResult = null;
    resList.innerHTML = '';
    sInput.value = '';
    sInput.focus();
};

const setActiveResult = (element) => {
    document.querySelectorAll('.focus').forEach((item) => item.classList.remove('focus'));
    if (!element) return;
    element.focus();
    element.parentElement?.classList.add('focus');
};

const tokenize = (raw) =>
    raw
        .trim()
        .toLowerCase()
        .split(/\s+/)
        .filter(Boolean);

// 在文本中查找所有关键词的命中区间 [start, end)
const findRanges = (lowerText, terms) => {
    const ranges = [];
    for (const term of terms) {
        let from = 0;
        while (true) {
            const idx = lowerText.indexOf(term, from);
            if (idx === -1) break;
            ranges.push([idx, idx + term.length]);
            from = idx + Math.max(1, term.length);
            if (ranges.length >= 200) return ranges;
        }
    }
    return ranges;
};

// 合并重叠区间，并安全转义 HTML 后包裹 <mark>
const highlightSafe = (text, terms) => {
    if (!text) return '';
    const lower = text.toLowerCase();
    const rawRanges = findRanges(lower, terms).sort((a, b) => a[0] - b[0] || b[1] - a[1]);
    if (!rawRanges.length) return escapeHtml(text);

    const merged = [rawRanges[0]];
    for (let i = 1; i < rawRanges.length; i++) {
        const prev = merged[merged.length - 1];
        const cur = rawRanges[i];
        if (cur[0] <= prev[1]) {
            prev[1] = Math.max(prev[1], cur[1]);
        } else {
            merged.push(cur);
        }
    }

    let out = '';
    let cursor = 0;
    for (const [s, e] of merged) {
        if (s > cursor) out += escapeHtml(text.slice(cursor, s));
        out += '<mark>' + escapeHtml(text.slice(s, e)) + '</mark>';
        cursor = e;
    }
    if (cursor < text.length) out += escapeHtml(text.slice(cursor));
    return out;
};

// 从长正文中抽取最多 maxSnippets 个不重叠的上下文片段
const buildSnippets = (content, terms, maxSnippets = 2, snippetLen = 130) => {
    if (!content) return [];
    const lower = content.toLowerCase();
    const hits = [];

    for (const term of terms) {
        let from = 0;
        let countForTerm = 0;
        while (countForTerm < 6) {
            const idx = lower.indexOf(term, from);
            if (idx === -1) break;
            hits.push({ start: idx, end: idx + term.length, term });
            from = idx + Math.max(1, term.length);
            countForTerm++;
        }
    }

    if (!hits.length) {
        const head = content.trim().slice(0, snippetLen);
        return [head + (content.length > snippetLen ? '…' : '')];
    }

    hits.sort((a, b) => a.start - b.start);

    const windows = [];
    for (const hit of hits) {
        const pad = Math.max(24, Math.floor((snippetLen - (hit.end - hit.start)) / 2));
        const ws = Math.max(0, hit.start - pad);
        const we = Math.min(content.length, hit.end + pad);
        const overlap = windows.some((w) => ws < w.end && we > w.start);
        if (overlap) continue;
        windows.push({ start: ws, end: we });
        if (windows.length >= maxSnippets) break;
    }

    return windows.map((w) => {
        let text = content.slice(w.start, w.end).replace(/\s+/g, ' ').trim();
        if (w.start > 0) text = '…' + text;
        if (w.end < content.length) text = text + '…';
        return text;
    });
};

const searchDocs = (query) => {
    const terms = tokenize(query);
    if (!terms.length) return [];

    const results = [];
    for (const doc of docs) {
        let matchedAll = true;
        let score = 0;
        let totalContentHits = 0;

        for (const term of terms) {
            const inTitle = doc._title.indexOf(term);
            const inCat = doc._cats.indexOf(term);
            const inContent = doc._content.indexOf(term);

            if (inTitle === -1 && inCat === -1 && inContent === -1) {
                matchedAll = false;
                break;
            }

            if (inTitle !== -1) {
                score += 120;
                if (inTitle === 0) score += 30;
            }
            if (inCat !== -1) score += 60;

            if (inContent !== -1) {
                // 统计正文命中次数（封顶防超长文刷分）
                let count = 0;
                let from = 0;
                while (count < 25) {
                    const idx = doc._content.indexOf(term, from);
                    if (idx === -1) break;
                    count++;
                    from = idx + term.length;
                }
                totalContentHits += count;
                score += Math.min(count, 10) * 6;
            }
        }

        if (!matchedAll) continue;

        // 多词完整短语加权
        const fullPhrase = terms.join(' ');
        if (terms.length > 1) {
            if (doc._title.includes(fullPhrase)) score += 100;
            if (doc._content.includes(fullPhrase)) score += 40;
        }

        results.push({ doc, score, terms, totalContentHits });
    }

    results.sort((a, b) => b.score - a.score || b.totalContentHits - a.totalContentHits);
    return results;
};

const renderResults = (results, query) => {
    resList.innerHTML = '';
    firstResult = lastResult = null;

    if (!query.trim()) return;

    if (!results.length) {
        const empty = document.createElement('li');
        empty.className = 'search-result-item';
        empty.style.cursor = 'default';
        empty.innerHTML = `<div class="search-result-preview">没有找到包含「${escapeHtml(query.trim())}」的内容，试试更短的关键词或空格分词。</div>`;
        resList.appendChild(empty);
        return;
    }

    const fragment = document.createDocumentFragment();

    for (const { doc, terms, totalContentHits } of results) {
        const li = document.createElement('li');
        li.className = 'search-result-item';

        const titleDiv = document.createElement('div');
        titleDiv.className = 'search-result-title';
        titleDiv.innerHTML = highlightSafe(doc.title, terms);

        if (doc.categories && doc.categories.length) {
            const metaSpan = document.createElement('span');
            metaSpan.style.fontSize = '12px';
            metaSpan.style.fontWeight = '400';
            metaSpan.style.color = 'var(--secondary)';
            metaSpan.textContent = doc.categories.join(' / ') + (totalContentHits > 0 ? ` · ${totalContentHits} 处` : '');
            titleDiv.appendChild(metaSpan);
        }

        const previewDiv = document.createElement('div');
        previewDiv.className = 'search-result-preview';
        const snippets = buildSnippets(doc.content, terms, 2, 135);
        previewDiv.innerHTML = snippets
            .map((s) => `<div>${highlightSafe(s, terms)}</div>`)
            .join('');

        const link = document.createElement('a');
        link.className = 'entry-link';
        link.href = doc.permalink;
        link.setAttribute('aria-label', doc.title);

        li.appendChild(titleDiv);
        li.appendChild(previewDiv);
        li.appendChild(link);
        fragment.appendChild(li);
    }

    resList.appendChild(fragment);
    firstResult = resList.firstElementChild;
    lastResult = resList.lastElementChild;
};

const performSearch = () => {
    if (!docs.length) return;
    const query = sInput.value;
    renderResults(searchDocs(query), query);
};

const fetchIndex = async () => {
    const candidates = ['../index.json', './index.json', '/my-blog/index.json', '/index.json'];
    for (const url of candidates) {
        try {
            const res = await fetch(url);
            if (res.ok) return await res.json();
        } catch {}
    }
    throw new Error('Search index load failed');
};

const initSearch = async () => {
    if (!sInput || !resList) return;
    sInput.disabled = false;
    sInput.focus();

    try {
        const data = await fetchIndex();
        if (Array.isArray(data)) {
            docs = data.map((item) => {
                const cats = Array.isArray(item.categories) ? item.categories : [];
                const cleanContent = (item.content || '').replace(/\s+/g, ' ');
                return {
                    ...item,
                    categories: cats,
                    content: cleanContent,
                    _title: (item.title || '').toLowerCase(),
                    _cats: cats.join(' ').toLowerCase(),
                    _content: cleanContent.toLowerCase()
                };
            });
            if (sInput.value.trim()) performSearch();
        }
    } catch (error) {
        console.error(error);
    }
};

window.addEventListener('load', initSearch);
sInput?.addEventListener('input', debounce(performSearch, 100));
sInput?.addEventListener('search', () => {
    if (!sInput.value) reset();
});

document.addEventListener('keydown', (event) => {
    const { key } = event;
    const active = document.activeElement;
    const isInSearchBox = searchBox?.contains(active);

    if (key === 'Escape') {
        reset();
        return;
    }

    if (!firstResult || !isInSearchBox) return;

    if (key === 'ArrowDown') {
        event.preventDefault();
        if (active === sInput) {
            setActiveResult(firstResult.querySelector('.entry-link'));
        } else if (active?.parentElement !== lastResult) {
            setActiveResult(active?.parentElement?.nextElementSibling?.querySelector('.entry-link'));
        }
    } else if (key === 'ArrowUp') {
        event.preventDefault();
        if (active?.parentElement === firstResult) {
            setActiveResult(sInput);
        } else if (active !== sInput) {
            setActiveResult(active?.parentElement?.previousElementSibling?.querySelector('.entry-link'));
        }
    } else if (key === 'ArrowRight' || key === 'Enter') {
        if (active?.matches?.('.entry-link')) {
            active.click();
        }
    }
});
