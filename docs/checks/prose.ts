// The word rules of checks/consistency.mts: British spelling, and sentence case in headings.

/** American spellings and their British forms (prose only). */
export const BRITISH: Readonly<Record<string, string>> = {
  color: 'colour',
  colors: 'colours',
  colored: 'coloured',
  coloring: 'colouring',
  analyze: 'analyse',
  analyzes: 'analyses',
  analyzed: 'analysed',
  analyzing: 'analysing',
  analyzer: 'analyser',
  organize: 'organise',
  organized: 'organised',
  organizes: 'organises',
  organizing: 'organising',
  organization: 'organisation',
  organizations: 'organisations',
  summarize: 'summarise',
  summarizes: 'summarises',
  summarized: 'summarised',
  summarizing: 'summarising',
  personalized: 'personalised',
  optimize: 'optimise',
  optimized: 'optimised',
  optimizing: 'optimising',
  optimization: 'optimisation',
  standardize: 'standardise',
  standardized: 'standardised',
  normalize: 'normalise',
  normalized: 'normalised',
  normalization: 'normalisation',
  visualize: 'visualise',
  visualized: 'visualised',
  visualization: 'visualisation',
  visualizations: 'visualisations',
  recognize: 'recognise',
  recognized: 'recognised',
  prioritize: 'prioritise',
  prioritized: 'prioritised',
  customize: 'customise',
  customized: 'customised',
  initialize: 'initialise',
  initialized: 'initialised',
  behavior: 'behaviour',
  behaviors: 'behaviours',
  favor: 'favour',
  favorite: 'favourite',
  center: 'centre',
  centers: 'centres',
  catalog: 'catalogue',
  catalogs: 'catalogues',
  modeling: 'modelling',
  labeled: 'labelled',
  labeling: 'labelling',
  canceled: 'cancelled',
  traveling: 'travelling',
  license: 'licence',
  defense: 'defence',
  gray: 'grey',
  tumor: 'tumour',
  tumors: 'tumours',
  pediatric: 'paediatric',
  hematology: 'haematology',
  leukemia: 'leukaemia',
  anemia: 'anaemia',
}

/** Names that keep the American spelling: they are the names of things (GWAS Catalog, MIT License). */
const NAMED = /^(?:GWAS|PGS|EBI|NHGRI-EBI|OpenClaw|MIT|Apache|BSD|GNU|Public|Commons)$/u

/** What comes before the noun "licence". */
const LICENCE_NOUN =
  /^(?:a|an|the|this|that|its|their|your|our|any|each|same|data|model|software|code|permissive|open|cc0|cc-by)$/u

/** An American spelling that is right where it stands: a thing's name, or the verb "to license". */
const isRight = (word: string, before: string): boolean =>
  (/^[A-Z]/u.test(word) && NAMED.test(before)) ||
  // "license" is the British verb too: only the noun (after a determiner) is "licence".
  (/^licen[sc]e$/iu.test(word) && !LICENCE_NOUN.test(before.toLowerCase()))

/**
 * The American spellings in prose, each with the word before it. Identifiers are not prose: a token
 * with a hyphen, underscore, slash, dot or digit (analyze-fasta, catalog.json) is skipped, as is an
 * all-capitals word (LICENSE, the file).
 */
export function americanWords(text: string): [string, string][] {
  const tokens = text.split(/\s+/u)
  return tokens
    .map((token, i): [string, string] => [
      token.replaceAll(/^[("'“‘]+|[)"'”’,;:.!?]+$/gu, ''),
      (tokens[i - 1] ?? '').replaceAll(/[^\w-]/gu, ''),
    ])
    .filter(([w]) => !/[-_/.@#\d]/u.test(w) && w !== w.toUpperCase() && BRITISH[w.toLowerCase()] !== undefined)
    .filter(([w, before]) => !isRight(w, before))
}

/**
 * The capitalised common words of a heading after its first word: two or more are title case. A word
 * after a colon, a full stop or a dash starts a new phrase and may keep its capital, as may a proper name.
 */
export function capitalWords(heading: string, proper: ReadonlySet<string>): string[] {
  const words = heading.split(/\s+/u)
  const startsPhrase = (i: number): boolean => i === 0 || /[:.?!]$|^[—–·-]$/u.test(words[i - 1] ?? '')
  return words.filter(
    (w, i) => !startsPhrase(i) && /^\p{Lu}[\p{Ll}'’]+[,;)]*$/u.test(w) && !proper.has(w.replace(/[,;)]+$/u, '')),
  )
}
