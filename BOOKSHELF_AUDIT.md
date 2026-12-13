# Bookshelf audit

Audit of the 96 books on `/bookshelf`, completed 2026-12-09. Every entry was checked individually: the cover image was looked at against the intended title and author, and its bibliographic data was taken from the edition record the image belongs to.

## Summary

| | |
|---|---|
| Total books | 100 |
| Verified covers | 100 |
| Missing covers (unverified, placeholder shown) | 0 |
| Covers changed in this audit | 57 |
| …of which were wrong (wrong edition, partial or shared volume, audiobook, ebook, sticker, film still, magazine, title page, wrong language) | 25 |
| …improved for edition preference or traceability | 32 |
| Low-resolution covers (source under 250 px) | 5 |
| Covers with an ISBN | 94 |
| Image sources | Open Library Covers API: 94 · Wikipedia / Wikimedia Commons: 4 · Author’s official site: 1 · Publisher’s site: 1 |

## Method

1. For each book, edition candidates were collected from Open Library (search by exact title and author, then the work's full edition list) and, for named editions, by ISBN lookup. An ISBN lookup only counted when the returned record had the right title and author; several guessed ISBNs returned unrelated books and were discarded.
2. Candidates were filtered by language (all titles are listed in English, so English editions throughout) and ranked by publisher (Penguin Classics, Everyman, Oxford World's Classics, Gallimard/Folio/Pléiade, Cambridge, Princeton, Norton, Hackett, first editions).
3. Labelled contact sheets of the candidates (cover, publisher, year, ISBN) were inspected by eye. Rejected on sight: summaries and study guides, self-published or print-on-demand reprints, audiobook and ebook covers, film tie-ins, partial volumes, omnibus volumes, covers with stickers, barcodes or library stamps, and title pages presented as covers.
4. For every chosen image, the Open Library cover record was used to confirm that the image belongs to the chosen edition record (all 91 Open Library covers do); ISBN, publisher, year and language come from that edition record. Where the cover or ISBN contradicts the record, the record was corrected and the correction is noted below.
5. The original-resolution image was downloaded, flattened on white, resized to at most 480 px wide without enlargement or cropping, and saved as WebP under a descriptive name (`author-title.webp`).
6. A final contact sheet of all 96 entries (`BOOKSHELF_CONTACT_SHEET.jpg`) was inspected cover by cover; three further problems found there were fixed (Le Rouge et le Noir sticker, The Red Book title page, a misattributed Steve Jobs scan).

Covers are stored in `public/images/bookshelf/`. The data lives in `src/data/bookshelf.ts`; each book records `coverStatus`, `coverSourceUrl` and `edition { publisher, year, language, isbn }`. Missing values are left empty, never guessed.

**Rendering policy.** `coverStatus` and `edition` are audit metadata only and never hide a cover. Each card shows its local file; if that fails to load it retries the original source (`coverSourceUrl`, Open Library `-L` rendition or Wikimedia), and only then shows a title-and-author placeholder.

**Catalogue change (2026-12-13, Hughes).** *Howard Hughes: His Life and Madness* (Barlett & Steele; first published 1979 as *Empire*) was added at the end of Biography, using the W. W. Norton 2004 paperback cover (Open Library OL3305986M). The 1979 *Empire* hardcover scans on Open Library show only the bare cloth binding and were rejected.

**Catalogue change (2026-12-13, Tesla).** *Wizard: The Life and Times of Nikola Tesla* (Marc J. Seifer) was added to Biography after *Memoirs*, using the 1996 first-edition hardcover cover (Open Library OL8612509M).

**Catalogue change (2026-12-13, Alexander).** *Alexander the Great* by Robin Lane Fox was replaced by *Alexander the Great* by Philip Freeman, using the Simon & Schuster 2011 hardcover cover (Open Library OL24880665M; the record's larger scan is a title page and was rejected).

**Catalogue change (2026-12-13, Biography).** *Personal Narrative of a Pilgrimage to Al-Madinah and Meccah* (Burton) was replaced by *The Highly Civilized Man: Richard Burton and the Victorian World* (Dane Kennedy), using the Harvard University Press 2005 hardcover cover (Open Library OL3420489M).

**Catalogue change (2026-12-13).** *Lifespan* (David A. Sinclair) and *Ending Aging* (Aubrey de Grey) were added to Science. *Lifespan* uses the Thorsons 2019 paperback cover (the Atria hardcover scan on Open Library is only 144 px). For *Ending Aging*, the only Open Library image (2007 St. Martin's Press hardcover) is a title page and was rejected; the Wikipedia cover reads "With a new afterword", which identifies the 2008 St. Martin's Griffin paperback.

**Catalogue change (2026-12-09).** *Eudemian Ethics* and *Magna Moralia* were removed at the owner's request and replaced by *Politics* (Aristotle); *Metaphysics* was already on the shelf. The *Politics* cover (Oxford World's Classics, 2009, ISBN 9780199538737) was checked the same way as the others.

## Outstanding verification issues

- **Edition compromises** (authentic cover of the right work, but not the preferred edition): *Molecular Biology of the Cell* (a large-format textbook) has its plain side margins trimmed to 2:3; *Stealing Fire* has no recorded publisher, year or ISBN (the author's site does not state them).
- **Low resolution** (authentic, but soft on high-density screens): Discourses (128 px), The Red Book (194 px), Napoleon: A Life (224 px), Steve Jobs (163 px), Churchill: Walking with Destiny (256 px). No sharper scan of the same edition was available.
- **Partial volumes** (the work is published in several volumes; the cover is the first): The World as Will and Representation, Memoirs.
- Most Open Library scans are 290–350 px wide (the largest held for those editions). The 400 px target was met wherever a larger scan existed.

## Covers corrected in this audit

- **Nicomachean Ethics** — Was an **ebook** cover (Standard Ebooks) → Penguin Classics.
- **Summa Theologiae** — Was a **single Blackfriars volume** (vol. 12, "Human Intelligence") → complete five-volume set.
- **Being and Time** — Was the 1927 German first edition for an English-listed title → Harper Perennial (English).
- **Essays** — Was a 1588 title page (Wikipedia) whose publisher did not match the infobox → Arléa complete edition with ISBN; then, once titles were set to English, Penguin Classics The Complete Essays.
- **The Book of the Courtier** — Was a 1549 Italian edition for an English-listed title → Penguin Classics.
- **Fear and Trembling** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Discourses** — Was an Elibron facsimile of **Volume II** only → Everyman *The Discourses*.
- **Meditations on First Philosophy** — Was the 1641 Latin title page for an English-listed title → Hackett (English).
- **On Duties** — Was the **Latin** text (Oxford Classical Texts, *De Officiis*) → Cambridge English translation, *On Duties*.
- **The Art of War** — Was a **self-published** reprint ("Independently Published") → Everyman's Library.
- **The Seducer's Diary** — Was *The Diary of a Seducer* (different title) → Princeton, *The Seducer's Diary*.
- **Tao Te Ching** — Edition record mixed English and Spanish translations → Penguin Classics.
- **Antifragile** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Discourse on Method** — Was the 1637 French title page for an English-listed title → Hackett (English).
- **The Red Book** — Was a **title page**, not a cover → Reader's Edition jacket.
- **Gödel, Escher, Bach: An Eternal Golden Braid** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **The Selfish Gene** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **The Double Helix** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **The Singularity Is Near** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **The Beginning of Infinity** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Life 3.0** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Superintelligence** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **The Alignment Problem** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **A Brief History of Time** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **The Black Swan** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Why We Sleep** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **The Blank Slate** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Stealing Fire** — Was the square **audiobook** edition → now the portrait print-edition cover from the author's official site.
- **The Evolution of Desire** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **The Odyssey** — Was a low-grade reprint (Hawk Press) → Norton, Emily Wilson (matching the Iliad).
- **In Search of Lost Time** — Was *Du côté de chez Swann* (**first volume only**) → complete text, Gallimard Quarto; then, once the title was changed to English, the complete English edition (Standard Ebooks).
- **The Brothers Karamazov** — Was a low-grade reprint (General Press) → Everyman's Library.
- **War and Peace** — Was the 1869 Russian title page for an English-listed title → Penguin Classics (English).
- **The Red and the Black** — Cover carried a **library barcode sticker** → Folio; then, once the title was changed to English, Penguin Classics (English).
- **Faust** — Was Oxford's **Faust: Part Two** only → Norton Critical Edition (both parts).
- **The Picture of Dorian Gray** — Was an issue of *Lippincott's Monthly Magazine* (a magazine, not the book) → Penguin Classics.
- **Foundation** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Neuromancer** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Atlas Shrugged** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Brave New World** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **1984** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Around the World in Eighty Days** — Was a French Hetzel binding for an English-listed title → Penguin Classics (English).
- **Gargantua and Pantagruel** — Dover Thrift → Penguin Classics (preferred publisher).
- **Journey to the End of the Night** — Was the 1932 French first edition for an English-listed title → New Directions (English).
- **Madame Bovary** — Was the 1857 first edition (Wikipedia image, no edition record) → Livre de Poche with ISBN; then Penguin Classics (English).
- **Don Quixote** — Was the 1605 Spanish title page for an English-listed title → Penguin (English).
- **Les Misérables** — Was a Livre de Poche cover carrying a **film still** → Pléiade single volume; then the Penguin Clothbound Classics edition (English).
- **Napoleon: A Life** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Leonardo da Vinci** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Wind, Sand and Stars** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Elon Musk** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Steve Jobs** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **The Rise of Theodore Roosevelt** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Memoirs** — Was the French Pléiade *Mémoires* for an English-listed title → Prion English edition.
- **The Snowball: Warren Buffett and the Business of Life** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.
- **Surely You're Joking, Mr. Feynman!** — Replaced a Wikipedia lead image (no edition identifier) with an edition traceable by ISBN.

## All entries

### Philosophy

| # | Title | Author | Cover edition | Year | Lang. | ISBN | Source | Status |
|---|---|---|---|---|---|---|---|---|
| 1 | Meditations | Marcus Aurelius | Penguin Classics | 2006 | English | 9780140449334 | [Open Library](https://openlibrary.org/books/OL7355488M) · [image](https://covers.openlibrary.org/b/id/104363.jpg) | ✅ verified |
| 2 | Nicomachean Ethics | Aristotle | Penguin Classics | 2003 | English | 9780140449495 | [Open Library](https://openlibrary.org/books/OL7355496M) · [image](https://covers.openlibrary.org/b/id/104370.jpg) | ✅ verified |
| 3 | Metaphysics | Aristotle | Penguin Books | 1998 | English | 0140446192 | [Open Library](https://openlibrary.org/books/OL117863M) · [image](https://covers.openlibrary.org/b/id/14368419.jpg) | ✅ verified |
| 4 | Pensées | Blaise Pascal | Penguin Classics | 1995 | English | 0140446451 | [Open Library](https://openlibrary.org/books/OL1027840M) · [image](https://covers.openlibrary.org/b/id/104189.jpg) | ✅ verified |
| 5 | Critique of Pure Reason | Immanuel Kant | Penguin Classics, Penguin | 2008 | English | 9780140447477 | [Open Library](https://openlibrary.org/books/OL7355400M) · [image](https://covers.openlibrary.org/b/id/104255.jpg) | ✅ verified |
| 6 | The Republic | Plato | Penguin Books | 2012 | English | 9780141442433 | [Open Library](https://openlibrary.org/books/OL29121509M) · [image](https://covers.openlibrary.org/b/id/14410204.jpg) | ✅ verified |
| 7 | Phenomenology of Spirit | Georg Wilhelm Friedrich Hegel | Clarendon Press | 1979 | English | 0198245971 | [Open Library](https://openlibrary.org/books/OL22644986M) · [image](https://covers.openlibrary.org/b/id/8705795.jpg) | ✅ verified |
| 8 | Summa Theologiae | St. Thomas Aquinas | Christian Classics | 1981 | English | 0870610635 | [Open Library](https://openlibrary.org/books/OL3790173M) · [image](https://covers.openlibrary.org/b/id/659648.jpg) | ✅ verified |
| 9 | Being and Time | Martin Heidegger | Harper Perennial Modern Classics | 2008 | English | 9780061575594 | [Open Library](https://openlibrary.org/books/OL9953197M) · [image](https://covers.openlibrary.org/b/id/12680359.jpg) | ✅ verified |
| 10 | Ethics | Baruch Spinoza | Oxford University Press | 2000 | English | 0198752148 | [Open Library](https://openlibrary.org/books/OL51742M) · [image](https://covers.openlibrary.org/b/id/132399.jpg) | ✅ verified |
| 11 | Beyond Good and Evil | Friedrich Nietzsche | Penguin Books | 2003 | English | 014044923X | [Open Library](https://openlibrary.org/books/OL3701482M) · [image](https://covers.openlibrary.org/b/id/104352.jpg) | ✅ verified |
| 12 | Essays | Michel de Montaigne | Penguin Classics | 1993 | English | 0140446044 | [Open Library](https://openlibrary.org/books/OL1518084M) · [image](https://covers.openlibrary.org/b/id/104155.jpg) | ✅ verified |
| 13 | The Prince | Niccolò Machiavelli | Bantam Dell, Random House | 2003 | English | 9780553212785 | [Open Library](https://openlibrary.org/books/OL58076670M) · [image](https://covers.openlibrary.org/b/id/14850533.jpg) | ✅ verified |
| 14 | The Book of the Courtier | Baldassare Castiglione | Penguin Classics | 1976 | — | 9780140441925 | [Open Library](https://openlibrary.org/books/OL7355144M) · [image](https://covers.openlibrary.org/b/id/103748.jpg) | ✅ verified |
| 15 | Tractatus Logico-Philosophicus | Ludwig Wittgenstein | Dover Publications | 1999 | English | 0486404455 | [Open Library](https://openlibrary.org/books/OL375576M) · [image](https://covers.openlibrary.org/b/id/312609.jpg) | ✅ verified |
| 16 | Fear and Trembling | Søren Kierkegaard | Penguin Books, Viking Penguin | 1985 | English | 9780140444490 | [Open Library](https://openlibrary.org/books/OL2759063M) · [image](https://covers.openlibrary.org/b/id/104000.jpg) | ✅ verified |
| 17 | Politics | Aristotle | Oxford University Press | 2009 | English | 9780199538737 | [Open Library](https://openlibrary.org/books/OL62674195M) · [image](https://covers.openlibrary.org/b/id/15264375.jpg) | ✅ verified |
| 18 | Discourses | Epictetus | J.M. Dent, C.E. Tuttle, Everyman Paperback Classics, Orion Publishing Group, Limited | 1995 | English | 0460873121 | [Open Library](https://openlibrary.org/books/OL896324M) · [image](https://covers.openlibrary.org/b/id/3835626.jpg) | ✅ verified · low-res |
| 19 | The Consolation of Philosophy | Boethius | Oxford University Press | 2000 | English | 0192838830 | [Open Library](https://openlibrary.org/books/OL16977413M) · [image](https://covers.openlibrary.org/b/id/10079789.jpg) | ✅ verified |
| 20 | Meditations on First Philosophy | René Descartes | Hackett Pub. Co. | 1993 | English | 9780872201927 | [Open Library](https://openlibrary.org/books/OL1412710M) · [image](https://covers.openlibrary.org/b/id/662214.jpg) | ✅ verified |
| 21 | On Liberty | John Stuart Mill | Penguin Classics | 1982 | English | 9780140432077 | [Open Library](https://openlibrary.org/books/OL7354759M) · [image](https://covers.openlibrary.org/b/id/15271427.jpg) | ✅ verified |
| 22 | Leviathan | Thomas Hobbes | Andrew Crooke, London | 1651 | English | — | [Wikimedia](https://commons.wikimedia.org/wiki/File:Leviathan_frontispiece_cropped_British_Museum.jpg) | ✅ verified |
| 23 | On Duties | Cicero | Cambridge University Press | 1991 | English | 0521343380 | [Open Library](https://openlibrary.org/books/OL2203617M) · [image](https://covers.openlibrary.org/b/id/334299.jpg) | ✅ verified |
| 24 | The Art of War | Sun Tzu | Everyman's Library | 2018 | English | 9781101908006 | [Open Library](https://openlibrary.org/books/OL26948998M) · [image](https://covers.openlibrary.org/b/id/13851443.jpg) | ✅ verified |
| 25 | Physics | Aristotle | Oxford University Press, USA | 1999 | English | 9780192835864 | [Open Library](https://openlibrary.org/books/OL7384159M) · [image](https://covers.openlibrary.org/b/id/119340.jpg) | ✅ verified |
| 26 | Thus Spoke Zarathustra | Friedrich Nietzsche | Oxford University Press | 2005 | English | 0192805835 | [Open Library](https://openlibrary.org/books/OL3404142M) · [image](https://covers.openlibrary.org/b/id/118061.jpg) | ✅ verified |
| 27 | The Seducer's Diary | Søren Kierkegaard | Princeton University Press | 1997 | English | 9780691017372 | [Open Library](https://openlibrary.org/books/OL665064M) · [image](https://covers.openlibrary.org/b/id/440202.jpg) | ✅ verified |
| 28 | Tao Te Ching | Laozi | Penguin Classics | 1964 | English | 9780140441314 | [Open Library](https://openlibrary.org/books/OL7355111M) · [image](https://covers.openlibrary.org/b/id/14572066.jpg) | ✅ verified |
| 29 | Antifragile | Nassim Nicholas Taleb | Random House Publishing Group | 2014 | English | 9780812979688 | [Open Library](https://openlibrary.org/books/OL28789662M) · [image](https://covers.openlibrary.org/b/id/12954259.jpg) | ✅ verified |
| 30 | The Sovereign Individual | James Dale Davidson & William Rees-Mogg | Humanity Press/prometheus Bk | 1997 | — | 9780333662083 | [Open Library](https://openlibrary.org/books/OL9351392M) · [image](https://covers.openlibrary.org/b/id/199355.jpg) | ✅ verified |
| 31 | Things Hidden Since the Foundation of the World | René Girard | Stanford University Press | 1987 | English | 0804714037 | [Open Library](https://openlibrary.org/books/OL2745067M) · [image](https://covers.openlibrary.org/b/id/14546422.jpg) | ✅ verified |
| 32 | Democracy in America | Alexis de Tocqueville | Penguin | 2003 | English | 0140447601 | [Open Library](https://openlibrary.org/books/OL3318113M) · [image](https://covers.openlibrary.org/b/id/104267.jpg) | ✅ verified |
| 33 | The World as Will and Representation | Arthur Schopenhauer | Cambridge University Press | 2010 | English | 9780521871846 | [Open Library](https://openlibrary.org/books/OL24524028M) · [image](https://covers.openlibrary.org/b/id/10014107.jpg) | ✅ verified |
| 34 | Discourse on Method | René Descartes | Hackett Pub. Co. | 1998 | English | 0872204227 | [Open Library](https://openlibrary.org/books/OL369694M) · [image](https://covers.openlibrary.org/b/id/662305.jpg) | ✅ verified |
| 35 | The Red Book | Carl Gustav Jung | W. W. Norton & Company | — | English | 9780393089080 | [Open Library](https://openlibrary.org/books/OL27216016M) · [image](https://covers.openlibrary.org/b/id/15226627.jpg) | ✅ verified · low-res |

### Science

| # | Title | Author | Cover edition | Year | Lang. | ISBN | Source | Status |
|---|---|---|---|---|---|---|---|---|
| 36 | Gödel, Escher, Bach: An Eternal Golden Braid | Douglas Hofstadter | Basic Books | 1999 | English | 9780465026562 | [Open Library](https://openlibrary.org/books/OL26435358M) · [image](https://covers.openlibrary.org/b/id/14368453.jpg) | ✅ verified |
| 37 | The Selfish Gene | Richard Dawkins | Oxford University Press | 1976 | English | 019857519X | [Open Library](https://openlibrary.org/books/OL4588623M) · [image](https://covers.openlibrary.org/b/id/14587394.jpg) | ✅ verified |
| 38 | The Double Helix | James D. Watson | a Touchstone book, published by Simon & Schuster, Touchstone | 2001 | English | 9780743216302 | [Open Library](https://openlibrary.org/books/OL18290353M) · [image](https://covers.openlibrary.org/b/id/7305276.jpg) | ✅ verified |
| 39 | Molecular Biology of the Cell | Bruce Alberts et al. | Garland Pub. | 1994 | English | 0815316194 | [Open Library](https://openlibrary.org/books/OL1434070M) · [image](https://covers.openlibrary.org/b/id/15221831.jpg) | ✅ verified |
| 40 | The Singularity Is Near | Ray Kurzweil | Viking Adult | 2005 | English | 9780670033843 | [Open Library](https://openlibrary.org/books/OL7641290M) · [image](https://covers.openlibrary.org/b/id/400518.jpg) | ✅ verified |
| 41 | The Beginning of Infinity | David Deutsch | Penguin Books | 2012 | — | 9780143121350 | [Open Library](https://openlibrary.org/books/OL32236563M) · [image](https://covers.openlibrary.org/b/id/10870600.jpg) | ✅ verified |
| 42 | Life 3.0 | Max Tegmark | Alfred A. Knopf | 2017 | English | 9781101946596 | [Open Library](https://openlibrary.org/books/OL26930664M) · [image](https://covers.openlibrary.org/b/id/15104654.jpg) | ✅ verified |
| 43 | Superintelligence | Nick Bostrom | Oxford University Press | 2014 | English | 0199678111 | [Open Library](https://openlibrary.org/books/OL26411066M) · [image](https://covers.openlibrary.org/b/id/8113388.jpg) | ✅ verified |
| 44 | The Alignment Problem | Brian Christian | W. W. Norton & Company | 2020 | — | 9780393635829 | [Open Library](https://openlibrary.org/books/OL28126189M) · [image](https://covers.openlibrary.org/b/id/13162637.jpg) | ✅ verified |
| 45 | On the Origin of Species | Charles Darwin | Oxford University Press, USA | 1998 | English | 9780192834386 | [Open Library](https://openlibrary.org/books/OL7384050M) · [image](https://covers.openlibrary.org/b/id/119196.jpg) | ✅ verified |
| 46 | A Brief History of Time | Stephen Hawking | Bantam Books | 1988 | English | 9780553053401 | [Open Library](https://openlibrary.org/books/OL7816640M) · [image](https://covers.openlibrary.org/b/id/367792.jpg) | ✅ verified |
| 47 | The Black Swan | Nassim Nicholas Taleb | Random House | 2007 | English | 9781400063512 | [Open Library](https://openlibrary.org/books/OL8363756M) · [image](https://covers.openlibrary.org/b/id/746472.jpg) | ✅ verified |
| 48 | The Blank Slate | Steven Pinker | Viking Adult | 2002 | English | 9780670031511 | [Open Library](https://openlibrary.org/books/OL7641193M) · [image](https://covers.openlibrary.org/b/id/400293.jpg) | ✅ verified |
| 49 | The Evolution of Desire | David M. Buss | Basic Books | 2003 | English | 9780465008025 | [Open Library](https://openlibrary.org/books/OL7593133M) · [image](https://covers.openlibrary.org/b/id/298280.jpg) | ✅ verified |
| 50 | Stealing Fire | Steven Kotler & Jamie Wheal | — | — | English | — | [Author's site](https://www.stevenkotler.com/books/stealing-fire) · [image](https://cdn.prod.website-files.com/67e41b0dbc9978222660ab9a/67e41b0dbc9978222660ac8a_Stealing%20Fire.webp) | ✅ verified |
| 51 | Ending Aging | Aubrey de Grey | St. Martin's Griffin | 2008 | English | 9780312367077 | [Wikipedia](https://en.wikipedia.org/wiki/Ending_Aging) · [image](https://upload.wikimedia.org/wikipedia/en/c/c2/Ending_Aging.jpg) | ✅ verified |
| 52 | Why We Sleep | Matthew Walker | Allen Lane | 2017 | — | 9780241269060 | [Open Library](https://openlibrary.org/books/OL28416821M) · [image](https://covers.openlibrary.org/b/id/10316416.jpg) | ✅ verified |
| 53 | Lifespan | David A. Sinclair | Thorsons | 2019 | English | 9780008380328 | [Open Library](https://openlibrary.org/books/OL28530815M) · [image](https://covers.openlibrary.org/b/id/10326965.jpg) | ✅ verified |

### Literature & Novels

| # | Title | Author | Cover edition | Year | Lang. | ISBN | Source | Status |
|---|---|---|---|---|---|---|---|---|
| 54 | The Iliad | Homer | W. W. Norton & Company, Inc. | 2023 | English | 9781324076148 | [Open Library](https://openlibrary.org/books/OL49950451M) · [image](https://covers.openlibrary.org/b/id/14546467.jpg) | ✅ verified |
| 55 | The Odyssey | Homer | Norton | 2017 | English | 9780393089059 | [Open Library](https://openlibrary.org/books/OL26401674M) · [image](https://covers.openlibrary.org/b/id/8100018.jpg) | ✅ verified |
| 56 | In Search of Lost Time | Marcel Proust | Standard Ebooks | 2023 | English | — | [Open Library](https://openlibrary.org/books/OL51733531M) · [image](https://covers.openlibrary.org/b/id/14634155.jpg) | ✅ verified |
| 57 | The Brothers Karamazov | Fyodor Dostoevsky | Everyman's Library Ltd | 1997 | English | 9781857150704 | [Open Library](https://openlibrary.org/books/OL8998454M) · [image](https://covers.openlibrary.org/b/id/908572.jpg) | ✅ verified |
| 58 | War and Peace | Leo Tolstoy | Penguin Classics | 2006 | English | 9780143039990 | [Open Library](https://openlibrary.org/books/OL7361811M) · [image](https://covers.openlibrary.org/b/id/111565.jpg) | ✅ verified |
| 59 | The Red and the Black | Stendhal | Penguin Classics | 2002 | English | 0140447644 | [Open Library](https://openlibrary.org/books/OL3702414M) · [image](https://covers.openlibrary.org/b/id/104272.jpg) | ✅ verified |
| 60 | The Divine Comedy | Dante Alighieri | Oxford University Press | 2008 | English | 9780199535644 | [Open Library](https://openlibrary.org/books/OL23158818M) · [image](https://covers.openlibrary.org/b/id/10629494.jpg) | ✅ verified |
| 61 | The Count of Monte Cristo | Alexandre Dumas | Oxford University Press, USA | 1991 | English | 9780192827159 | [Open Library](https://openlibrary.org/books/OL7383853M) · [image](https://covers.openlibrary.org/b/id/118709.jpg) | ✅ verified |
| 62 | Faust | Johann Wolfgang von Goethe | W. W. Norton | 2000 | English | 9780393972825 | [Open Library](https://openlibrary.org/books/OL7458920M) · [image](https://covers.openlibrary.org/b/id/252749.jpg) | ✅ verified |
| 63 | The Picture of Dorian Gray | Oscar Wilde | Penguin Books | 2003 | English | 9780141439570 | [Open Library](https://openlibrary.org/books/OL3701357M) · [image](https://covers.openlibrary.org/b/id/15259210.jpg) | ✅ verified |
| 64 | Foundation | Isaac Asimov | Spectra, Bantam Books | 1991 | English | 9780553293357 | [Open Library](https://openlibrary.org/books/OL7825249M) · [image](https://covers.openlibrary.org/b/id/9300825.jpg) | ✅ verified |
| 65 | Neuromancer | William Gibson | Ace Books | 1984 | English | 9780441569571 | [Open Library](https://openlibrary.org/books/OL26772744M) · [image](https://covers.openlibrary.org/b/id/8423829.jpg) | ✅ verified |
| 66 | Atlas Shrugged | Ayn Rand | Signet | 1996 | English | 9780451191144 | [Open Library](https://openlibrary.org/books/OL24739808M) · [image](https://covers.openlibrary.org/b/id/6793507.jpg) | ✅ verified |
| 67 | Brave New World | Aldous Huxley | Vintage | 2004 | English | 9780099477464 | [Open Library](https://openlibrary.org/books/OL9273490M) · [image](https://covers.openlibrary.org/b/id/11270166.jpg) | ✅ verified |
| 68 | 1984 | George Orwell | Penguin Books | 2011 | English | 9780143440314 | [Open Library](https://openlibrary.org/books/OL42959392M) · [image](https://covers.openlibrary.org/b/id/15255318.jpg) | ✅ verified |
| 69 | Lost Illusions | Honoré de Balzac | Penguin | 1971 | English / French | 0140442510 | [Open Library](https://openlibrary.org/books/OL4424266M) · [image](https://covers.openlibrary.org/b/id/103808.jpg) | ✅ verified |
| 70 | Around the World in Eighty Days | Jules Verne | Penguin Books | 2004 | English | 9780140449068 | [Open Library](https://openlibrary.org/books/OL3383804M) · [image](https://covers.openlibrary.org/b/id/104335.jpg) | ✅ verified |
| 71 | Gargantua and Pantagruel | François Rabelais | Penguin Classics | 1955 | — | 9780140440478 | [Open Library](https://openlibrary.org/books/OL7355059M) · [image](https://covers.openlibrary.org/b/id/103633.jpg) | ✅ verified |
| 72 | Journey to the End of the Night | Louis-Ferdinand Céline | New Directions | 1983 | English | 0811208478 | [Open Library](https://openlibrary.org/books/OL47449455M) · [image](https://covers.openlibrary.org/b/id/14052635.jpg) | ✅ verified |
| 73 | Madame Bovary | Gustave Flaubert | Penguin Classics | 2003 | English | 9780140449129 | [Open Library](https://openlibrary.org/books/OL22815322M) · [image](https://covers.openlibrary.org/b/id/9267027.jpg) | ✅ verified |
| 74 | Don Quixote | Miguel de Cervantes | Penguin Putnam | 2003 | English | 9780142437230 | [Open Library](https://openlibrary.org/books/OL22070067M) · [image](https://covers.openlibrary.org/b/id/12137158.jpg) | ✅ verified |
| 75 | Les Misérables | Victor Hugo | Penguin Classics (Clothbound) | 2012 | English | 9781846140495 | [Open Library](https://openlibrary.org/books/OL27629937M) · [image](https://covers.openlibrary.org/b/id/12667829.jpg) | ✅ verified |
| 76 | Self-Reliance | Ralph Waldo Emerson | Peter Pauper Press | 1967 | English | — | [Open Library](https://openlibrary.org/books/OL24453888M) · [image](https://covers.openlibrary.org/b/id/14845607.jpg) | ✅ verified |
| 77 | The Myth of Sisyphus | Albert Camus | Penguin Books Canada Ltd. | 2005 | — | 9780141023991 | [Open Library](https://openlibrary.org/books/OL7358725M) · [image](https://covers.openlibrary.org/b/id/107463.jpg) | ✅ verified |
| 78 | Dangerous Liaisons | Pierre Choderlos de Laclos | Penguin Classics | 2007 | English | 9780140449570 | [Open Library](https://openlibrary.org/books/OL7355501M) · [image](https://covers.openlibrary.org/b/id/104377.jpg) | ✅ verified |
| 79 | Cyrano de Bergerac | Edmond Rostand | Oxford University Press (Oxford World's Classics) | 2008 | English | 9780199539239 | [Open Library](https://openlibrary.org/books/OL23023656M) · [image](https://covers.openlibrary.org/b/id/11701676.jpg) | ✅ verified |

### Biography

| # | Title | Author | Cover edition | Year | Lang. | ISBN | Source | Status |
|---|---|---|---|---|---|---|---|---|
| 80 | Napoleon: A Life | Andrew Roberts | Viking | 2014 | English | 9780670025329 | [Open Library](https://openlibrary.org/books/OL26884776M) · [image](https://covers.openlibrary.org/b/id/9133218.jpg) | ✅ verified · low-res |
| 81 | Confessions | St. Augustine | Oxford University Press | 2008 | English | 9780199537822 | [Open Library](https://openlibrary.org/books/OL23154103M) · [image](https://covers.openlibrary.org/b/id/12489722.jpg) | ✅ verified |
| 82 | Leonardo da Vinci | Walter Isaacson | Simon & Schuster | 2017 | English | 9781501139154 | [Open Library](https://openlibrary.org/books/OL27102596M) · [image](https://covers.openlibrary.org/b/id/8740542.jpg) | ✅ verified |
| 83 | Story of My Life | Giacomo Casanova | Penguin Books | 2001 | English | 0140439153 | [Open Library](https://openlibrary.org/books/OL3942244M) · [image](https://covers.openlibrary.org/b/id/103572.jpg) | ✅ verified |
| 84 | Wind, Sand and Stars | Antoine de Saint-Exupéry | Harvest Books | 2002 | English | 9780156027496 | [Open Library](https://openlibrary.org/books/OL7365545M) · [image](https://covers.openlibrary.org/b/id/115615.jpg) | ✅ verified |
| 85 | Elon Musk | Walter Isaacson | Simon & Schuster | 2023 | English | 9781982181284 | [Open Library](https://openlibrary.org/books/OL48244766M) · [image](https://covers.openlibrary.org/b/id/14420016.jpg) | ✅ verified |
| 86 | Steve Jobs | Walter Isaacson | Simon & Schuster | 2011 | English | 9781451648539 | [Open Library](https://openlibrary.org/books/OL24981637M) · [image](https://covers.openlibrary.org/b/id/6901315.jpg) | ✅ verified · low-res |
| 87 | Memoirs from Beyond the Grave | François-René de Chateaubriand | Tradition | — | English | — | [Publisher's site](https://tradition.st/memoirs-from-beyond-the-grave/) · [image](https://tradition.st/wp-content/uploads/2024/07/Chateaubriand-768x1152.png) | ✅ verified |
| 88 | The Doors of Perception | Aldous Huxley | Chatto & Windus (UK) / Harper & Row (US) | 1954 | English | — | [Wikimedia](https://en.wikipedia.org/wiki/File:DoorsofPerception.jpg) | ✅ verified |
| 89 | Churchill: Walking with Destiny | Andrew Roberts | Allen Lane | 2018 | English | 9780241205631 | [Wikimedia](https://en.wikipedia.org/wiki/File:Churchill_(Andrew_Roberts_book_cover).jpg) | ✅ verified · low-res |
| 90 | The Rise of Theodore Roosevelt | Edmund Morris | Modern Library | 2001 | English | 0375756787 | [Open Library](https://openlibrary.org/books/OL3945800M) · [image](https://covers.openlibrary.org/b/id/230304.jpg) | ✅ verified |
| 91 | Alexander the Great | Philip Freeman | Simon & Schuster | 2011 | English | 9781416592808 | [Open Library](https://openlibrary.org/books/OL24880665M) · [image](https://covers.openlibrary.org/b/id/14648736.jpg) | ✅ verified |
| 92 | The Highly Civilized Man: Richard Burton and the Victorian World | Dane Kennedy | Harvard University Press | 2005 | English | 0674018621 | [Open Library](https://openlibrary.org/books/OL3420489M) · [image](https://covers.openlibrary.org/b/id/412481.jpg) | ✅ verified |
| 93 | Memoirs | Duc de Saint-Simon | Prion | 2000 | — | 9781853753527 | [Open Library](https://openlibrary.org/books/OL8981025M) · [image](https://covers.openlibrary.org/b/id/903383.jpg) | ✅ verified |
| 94 | Wizard: The Life and Times of Nikola Tesla | Marc J. Seifer | Citadel | 1996 | English | 9781559723299 | [Open Library](https://openlibrary.org/books/OL8612509M) · [image](https://covers.openlibrary.org/b/id/788140.jpg) | ✅ verified |
| 95 | The Snowball: Warren Buffett and the Business of Life | Alice Schroeder | Bloomsbury Publishing PLC | 2008 | — | 9780747598367 | [Open Library](https://openlibrary.org/books/OL32736919M) · [image](https://covers.openlibrary.org/b/id/11363161.jpg) | ✅ verified |
| 96 | Autobiography of a Yogi | Paramahansa Yogananda | Crystal Clarity Publishers | 2003 | English | 9781565891081 | [Open Library](https://openlibrary.org/books/OL8667003M) · [image](https://covers.openlibrary.org/b/id/805449.jpg) | ✅ verified |
| 97 | Surely You're Joking, Mr. Feynman! | Richard P. Feynman | W. W. Norton & Company | 1997 | English | 9780393316049 | [Open Library](https://openlibrary.org/books/OL7453403M) · [image](https://covers.openlibrary.org/b/id/249301.jpg) | ✅ verified |
| 98 | Poor Charlie's Almanack | Charles T. Munger, edited by Peter D. Kaufman | Stripe Press | 2023 | English | 9781953953230 | [Open Library](https://openlibrary.org/books/OL53001409M) · [image](https://covers.openlibrary.org/b/id/15101646.jpg) | ✅ verified |
| 99 | Extreme Ownership | Jocko Willink & Leif Babin | Macmillan Us | 2018 | — | 9781250270962 | [Open Library](https://openlibrary.org/books/OL28321311M) · [image](https://covers.openlibrary.org/b/id/10250457.jpg) | ✅ verified |
| 100 | Howard Hughes: His Life and Madness | Donald L. Barlett & James B. Steele | W. W. Norton | 2004 | English | 0393326020 | [Open Library](https://openlibrary.org/books/OL3305986M) · [image](https://covers.openlibrary.org/b/id/250784.jpg) | ✅ verified |

## Notes per entry

- **Metaphysics** — Open Library attaches this edition to the wrong work record ("La Poetica"); the edition title, ISBN and the cover itself (Penguin Classics, "Aristotle — The Metaphysics") confirm the Metaphysics.
- **Pensées** — Switched to an English edition at the owner's request (English titles and English-edition covers throughout). The scan was cropped to the cover's edge to remove a "Copyrighted Material" stamp printed in the scanner margin; the cover itself is untouched.
- **Summa Theologiae** — Photograph of the complete five-volume Christian Classics set (spines), not a single jacket. Chosen because every single-volume cover found was either one of the 61 Blackfriars volumes or an abridgement.
- **Essays** — Retitled in English (original title: Essais). Switched to an English edition at the owner's request (English titles and English-edition covers throughout). The cover reads The Complete Essays.
- **Discourses** — Low resolution (128 px source): the only scan of this Everyman edition. Exact work, verified, but will look soft on high-density screens.
- **Leviathan** — Engraved title page of the 1651 first edition (Abraham Bosse), British Museum impression via Wikimedia Commons, public domain. Publisher and year read from the plate itself.
- **The Art of War** — Everyman's Library (Peter Harris translation, named on the cover).
- **The Sovereign Individual** — Publisher as recorded by Open Library; the ISBN prefix (978-0-333) belongs to Macmillan.
- **The World as Will and Representation** — Volume 1 of the two-volume Cambridge Edition (the standard English edition is in two volumes).
- **The Red Book** — Reader's Edition (text edition). The only images filed under the 2009 folio edition (ISBN 9780393065671) are title-page scans, not the cover. Publisher read from the second scan of this edition record ("W. W. Norton & Company, New York · London"); Open Library gives no reliable year for this edition, so none is recorded. Low resolution (194 px source).
- **The Double Helix** — Touchstone edition with an introduction by Sylvia Nasar (named on the cover).
- **Molecular Biology of the Cell** — Large-format textbook (about 3:4): the plain red side margins were trimmed to the shelf's 2:3 proportion; all text and artwork are intact.
- **Why We Sleep** — Open Library lists Scribner, but the ISBN (978-0-241, Penguin UK) and the jacket ("allen lane") identify the UK Allen Lane first edition.
- **Stealing Fire** — Print-edition cover taken from the author's official site (stevenkotler.com), cropped from its product mockup to the cover itself. That page does not state the edition's publisher, year or ISBN, so they are left empty. Replaces the square audiobook cover used before.
- **In Search of Lost Time** — Retitled in English at the owner's request (original title: À la recherche du temps perdu). Shown in the complete one-volume English edition from Standard Ebooks (an ebook, so no ISBN); the printed English editions found were single volumes or square/3D box-set photos.
- **The Red and the Black** — Retitled in English at the owner's request (original title: Le Rouge et le Noir); cover switched from the French Folio edition to Penguin Classics. The edition record lists the publisher as Penguin Books, series Penguin Classics, as the cover shows.
- **Faust** — Norton Critical Edition containing both parts of the tragedy.
- **1984** — Penguin edition; the ISBN prefix (978-0-14-344) is Penguin India.
- **Madame Bovary** — Switched to an English edition at the owner's request (English titles and English-edition covers throughout).
- **Les Misérables** — Switched to an English edition at the owner's request (English titles and English-edition covers throughout).
- **Self-Reliance** — 1967 gift edition; pre-ISBN.
- **Dangerous Liaisons** — Retitled in English at the owner's request (original title: Les Liaisons dangereuses); cover switched from the French Folio edition to Penguin Classics, whose cover carries the English title.
- **Cyrano de Bergerac** — Switched to an English edition at the owner's request (English titles and English-edition covers throughout).
- **Napoleon: A Life** — Low resolution (224 px source): the only clean scan of the 2014 Viking first edition (the Penguin paperback scan carries a sticker).
- **Steve Jobs** — Low resolution (163 px source). A sharper scan filed under the same ISBN shows a "With a new afterword" badge, which belongs to a later paperback, so it was rejected as misattributed.
- **Memoirs from Beyond the Grave** — Switched to an English edition at the owner's request (English titles and English-edition covers throughout). English edition from its publisher's site (tradition.st), whose cover carries the English title; the page states no year or ISBN, and whether it is complete is not stated. Replaces the French Pléiade tome I.
- **The Doors of Perception** — Wikipedia captions it 'First edition, published in 1954'; the infobox lists both 1954 publishers without saying which jacket this is. No ISBN (pre-ISBN). Chosen because modern editions bundle Heaven and Hell.
- **Churchill: Walking with Destiny** — Wikipedia captions it 'First edition hardcover image'; publisher and ISBN from the article infobox (ISBN confirmed on Open Library as Churchill: Walking with Destiny, 2018). Non-free file, hosted at low resolution.
- **Memoirs** — Volume One (1691–1709) of the Prion English edition (Lucy Norton translation); English edition preferred to the French Pléiade.
- **Poor Charlie's Almanack** — Switched from the near-square Donning coffee-table edition to the portrait Stripe Press 2023 hardcover so the cover matches the shelf's proportions. Image from Open Library record OL53001409M (no ISBN on it); ISBN from the matching Stripe Press 2023 record OL42816926M.
- **Extreme Ownership** — Later edition with new foreword; the "#1 New York Times Bestseller" band is printed on the jacket, and the mark across "EX" is the SEAL trident of the design.

## Image rights

Cover artwork belongs to its publishers and artists. The images are shown at small size on a personal, non-commercial reading list, which is common practice; the 1651 *Leviathan* plate is public domain. Open Library images are served under its terms of use, and two covers are non-free files hosted by English Wikipedia.
