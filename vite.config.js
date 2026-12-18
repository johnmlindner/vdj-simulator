import { defineConfig } from 'vite';
export default defineConfig({
  base: '/vdj-simulator/',
  build: {
    outDir: 'dist',
    rollupOptions: { output: { manualChunks: { germline: ['./src/data/germline.js'] } } }
  }
});
