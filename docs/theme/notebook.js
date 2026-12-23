// Behaviour of the notebook pages. Loaded through additional-js in book.toml.
//
//  - Formulas. nb2book.py writes each one as <span class="nb-math">TeX</span>. KaTeX, vendored in
//    src/assets/katex/ and loaded with `defer` by theme/head.hbs, renders them here.
//  - Code. A button under the page title opens or closes every collapsed code cell of the page.
//    A page reached from the search opens the cells that hold a search term.
(() => {
    'use strict';

    function renderMath() {
        if (typeof katex === 'undefined') {
            // KaTeX did not load. notebook.css then shows the TeX source instead of nothing.
            document.documentElement.classList.add('nb-no-katex');
            return;
        }
        // The whole document, not only <main>: mdBook copies the headings of the page into the
        // sidebar, formulas included.
        for (const span of document.querySelectorAll('span.nb-math:not(.nb-done)')) {
            katex.render(span.textContent, span, {
                displayMode: span.classList.contains('nb-display'),
                throwOnError: false,
            });
            span.classList.add('nb-done');
        }
    }

    function addCodeSwitch() {
        const main = document.querySelector('main');
        const cells = main ? Array.from(main.querySelectorAll('details.nb-code')) : [];
        const title = main ? main.querySelector('h1') : null;
        if (!cells.length || !title) {
            return;
        }

        const button = document.createElement('button');
        button.type = 'button';
        const allOpen = () => cells.every(cell => cell.open);
        const label = () => {
            button.textContent = allOpen() ? 'Hide all code' : `Show all code (${cells.length} blocks)`;
        };
        button.addEventListener('click', () => {
            const open = !allOpen();
            for (const cell of cells) {
                cell.open = open;
            }
            label();
        });
        // `toggle` does not bubble, so listen while it is captured.
        main.addEventListener('toggle', label, true);
        label();

        const tools = document.createElement('p');
        tools.className = 'nb-tools';
        tools.appendChild(button);
        title.insertAdjacentElement('afterend', tools);

        // Arriving from a search result (?highlight=term+term): open the cells that hold a term.
        const terms = (new URLSearchParams(window.location.search).get('highlight') || '')
            .toLowerCase().split(/\s+/).filter(term => term.length > 1);
        if (terms.length) {
            for (const cell of cells) {
                const text = cell.textContent.toLowerCase();
                if (terms.some(term => text.includes(term))) {
                    cell.open = true;
                }
            }
        }
    }

    function start() {
        renderMath();
        addCodeSwitch();
    }

    // Scripts with `defer` (KaTeX) have run by the time DOMContentLoaded fires.
    if (document.readyState === 'loading') {
        document.addEventListener('DOMContentLoaded', start);
    } else {
        start();
    }
})();
