import redirects from '../redirects.json' with { type: 'json' }

export const moved: Readonly<Record<string, string>> = redirects

const escape = (text: string): string => text.replaceAll(/[&<>"']/gu, (c) => `&#${c.codePointAt(0)};`)

export function redirectPage(to: string): string {
  const url = escape(to)
  return `<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>This page has moved</title>
<link rel="canonical" href="${url}">
<meta name="robots" content="noindex">
<meta http-equiv="refresh" content="0; url=${url}">
<script>location.replace(location.hash ? ${JSON.stringify(to.replace(/#.*/u, ''))} + location.hash : ${JSON.stringify(to)})</script>
</head>
<body>
<p>This page has moved to <a href="${url}">${url}</a>.</p>
</body>
</html>
`
}
