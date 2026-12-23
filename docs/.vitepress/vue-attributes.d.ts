// Attributes that HTML allows and Vue's types leave out, for the strict template check (tsconfig.json).
// oxlint-disable-next-line unicorn/require-module-specifiers -- makes this file a module, so that it adds to 'vue'
export {}

declare module 'vue' {
  interface SVGAttributes {
    hidden?: boolean
  }
}
