// @ts-check
import { defineConfig } from 'astro/config';

// https://astro.build/config
export default defineConfig({
  redirects: {
    // Former URL of the first book page
    '/book': '/books/architecture-du-corps-et-de-lesprit/',
  },
});
