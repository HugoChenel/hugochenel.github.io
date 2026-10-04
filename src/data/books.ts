export interface Book {
  slug: string;
  title: string;
  genre: string;
  year: number;
  /** Path to the cover image under /public (2:3 ratio). While null, a typographic placeholder is rendered. */
  cover: string | null;
  tone: 'light' | 'dark';
}

export const books: Book[] = [
  {
    slug: 'architecture-du-corps-et-de-lesprit',
    title: 'Architecture du corps et de l’esprit',
    genre: 'Essai scientifique',
    year: 2027,
    cover: null, // e.g. '/assets/images/books/architecture-du-corps-et-de-lesprit.jpg'
    tone: 'light',
  },
  {
    slug: 'romantisme-brutal',
    title: 'Romantisme brutal',
    genre: 'Essai philosophique',
    year: 2028,
    cover: null, // e.g. '/assets/images/books/romantisme-brutal.jpg'
    tone: 'dark',
  },
];
