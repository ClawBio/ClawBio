import { defineAsyncComponent } from 'vue'
import { useData } from 'vitepress'
import type { Theme } from 'vitepress'
// The theme's own Inter is left out: styles.css brings the site's three typefaces.
import DefaultTheme, { VPButton } from 'vitepress/theme-without-fonts'
import { enhanceAppWithTabs } from 'vitepress-plugin-tabs/client'
import 'virtual:group-icons.css'
import './styles.css'
import Layout from './Layout.vue'
import { searchDialog } from './a11y/search-dialog.ts'
import { completeWidgets } from './a11y/widgets.ts'
import { instantToggle, markAppearance } from './appearance.ts'

export default {
  extends: DefaultTheme,
  Layout,
  enhanceApp({ app }) {
    enhanceAppWithTabs(app)
    const { isDark } = app.runWithContext(useData)
    app.provide('toggle-appearance', instantToggle(isDark))
    // The searchable list (skill catalog, benchmark leaderboard), loaded only on the pages that use it.
    app.component(
      'DataList',
      defineAsyncComponent(() => import('./components/DataList.vue')),
    )
    // A skill page's example run, and the catalogue's graph of every skill.
    app.component(
      'SkillDemo',
      defineAsyncComponent(() => import('./components/SkillDemo.vue')),
    )
    app.component(
      'SkillGraph',
      defineAsyncComponent(() => import('./components/SkillGraph.vue')),
    )
    // A setup walkthrough: the video and its steps.
    app.component(
      'StepVideo',
      defineAsyncComponent(() => import('./components/StepVideo.vue')),
    )
    // Markdown `{.md-button}` links render as VitePress' own button (.vitepress/md-links.ts).
    app.component('VPButton', VPButton)
    // In the browser only: the theme switch's state, the search box as a WAI-ARIA modal dialog with
    // focus returned on close, and what the menu button and the tabs leave out.
    if (typeof document !== 'undefined') {
      markAppearance(isDark.value)
      searchDialog()
      completeWidgets()
    }
  },
} satisfies Theme
