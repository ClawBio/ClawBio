// Side-effect CSS imports, Markdown read as text, and the virtual module from vitepress-plugin-group-icons.
declare module '*.css'
declare module 'virtual:group-icons.css'
declare module '*.md?raw' {
  const text: string
  export default text
}
