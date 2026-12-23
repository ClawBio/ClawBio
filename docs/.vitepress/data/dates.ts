/** A date as the site writes dates, in UTC: "26 Jul 2026" (en-GB's short September is "Sept"). */
export const siteDate = (iso: string): string =>
  new Date(iso)
    .toLocaleDateString('en-GB', { day: 'numeric', month: 'short', year: 'numeric', timeZone: 'UTC' })
    .replace('Sept', 'Sep')
