// For typescript-eslint's type-aware rules, which read .vue imports through TypeScript alone.
// vue-tsc resolves the real single-file components and ignores this fallback.
declare module '*.vue' {
  import type { DefineComponent } from 'vue'
  const component: DefineComponent
  export default component
}
