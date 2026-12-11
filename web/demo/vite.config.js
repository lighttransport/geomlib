import { defineConfig } from 'vite'
import { resolve } from 'node:path'

export default defineConfig({
  server: {
    port: 3000,
    headers: {
      'Cross-Origin-Opener-Policy': 'same-origin',
      'Cross-Origin-Embedder-Policy': 'require-corp'
    }
  },
  build: {
    target: 'esnext',
    rollupOptions: {
      input: {
        main: resolve(__dirname, 'index.html'),
        tangent: resolve(__dirname, 'tangent.html'),
        mcgp2d: resolve(__dirname, 'mcgp2d.html')
      }
    }
  },
  optimizeDeps: {
    exclude: ['geomlib.js']
  }
})
