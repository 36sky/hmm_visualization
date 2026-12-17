import { defineConfig } from 'vitest/config';
import react from '@vitejs/plugin-react';

// base './' lets the static build be hosted from any sub-path (GitHub Pages, etc.)
export default defineConfig({
  base: './',
  plugins: [react()],
  test: { environment: 'node' },
});
