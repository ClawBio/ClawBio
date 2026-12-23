---
title: 'Set Up an AI Coding Agent'
description: Choose an AI agent, install it, sign in, and install ClawBio. Written for biologists who have never used a terminal.
---

# Set Up an AI Coding Agent

<Badge type="tip" text="Beginner" /> <Badge type="info" text="~15 min" />

An AI agent is the fastest way into ClawBio if you do not code. You describe what you want in English; the agent installs the software, runs the analysis and reads the output back to you. This page explains what an agent is, helps you pick one, and gets it installed and signed in. The [landing page](/#start-here) has the five-step short version; this is the full one.

---

## What an agent is

A chatbot answers questions. An agent also acts on your computer: it can read and write files in a folder, run programs, and check what they produced. Under the hood there are three layers.

![Agent, Provider, Model](/assets/images/stack-of-agents.svg){.svg-light-bg}

- **Agent**: the program on your machine that reads files and runs commands. Claude Code, Codex, GitHub Copilot and OpenCode are agents.
- **Provider**: the company serving the model. Anthropic, OpenAI, GitHub, OpenRouter.
- **Model**: the language model doing the reasoning. Claude, GPT, Gemini, and open-weight models such as Qwen.

Most people pick the agent from the company they already pay, and never think about the other two layers. That is fine.

::: info Privacy
Your prompts and any file the agent reads go to the provider. Paid consumer plans from Anthropic and OpenAI state that they do not train on your data by default; check the current policy before uploading anything sensitive. Free models on OpenRouter may train on your interactions. Never give an agent a genome you are not allowed to share; the ClawBio demos ship with public data for exactly this reason.
:::

---

## Tutorial video

<!--@include: @/.vitepress/parts/setup-videos.md-->

---

## Choose an agent

| Agent              | Made by     | You need                                                                                 | Best for                                                            |
| ------------------ | ----------- | ---------------------------------------------------------------------------------------- | ------------------------------------------------------------------- |
| **Claude Code**    | Anthropic   | Claude Pro, Max, Team or Enterprise                                                      | The route the ClawBio tutorials assume. Skills install as a plugin. |
| **Codex**          | OpenAI      | ChatGPT Plus, Pro, Business or Enterprise                                                | Same idea, OpenAI's models.                                         |
| **GitHub Copilot** | GitHub      | A GitHub account; free for students via [GitHub Education](https://education.github.com) | Students. Runs inside VS Code with a graphical chat panel.          |
| **OpenCode**       | Open source | Any provider key, including [OpenRouter](https://openrouter.ai)                          | Open-weight or free models, or no vendor lock-in.                   |

Free Claude and free ChatGPT plans do not include the agent. If you are a student, Copilot is the zero-cost option and the [GitHub Education guide](/tutorials/github-education) walks through the sign-up with screenshots.

---

## Install

You need a terminal for one or two commands. On a Mac press <kbd>Cmd</kbd>+<kbd>Space</kbd>, type **Terminal**, press <kbd>Enter</kbd>. On Windows press the Windows key, type **PowerShell**, press <kbd>Enter</kbd> (your prompt starts with `PS C:\`). On Linux press <kbd>Ctrl</kbd>+<kbd>Alt</kbd>+<kbd>T</kbd>.

:::tabs
== Claude Code

**Mac, Linux, WSL**

```bash
curl -fsSL https://claude.ai/install.sh | bash
```

**Windows PowerShell**

```powershell
irm https://claude.ai/install.ps1 | iex
```

Also available as `brew install --cask claude-code` on a Mac and `winget install Anthropic.ClaudeCode` on Windows. The native installer above updates itself; the other two do not.

Open a **new** terminal and confirm:

```bash
claude --version
```

Prefer not to use a terminal at all? The [Claude Code desktop app](https://claude.com/download) gives you the same agent with a window and buttons.

Requirements: macOS 13+, Windows 10 or later, or Ubuntu 20.04+; 4 GB RAM; an internet connection. Official docs: [code.claude.com/docs](https://code.claude.com/docs/en/setup).

== Codex

**Mac, Linux, WSL**

```bash
curl -fsSL https://chatgpt.com/codex/install.sh | sh
```

**Windows, or any machine with Node.js already installed**

```powershell
npm install -g @openai/codex
```

Open a **new** terminal and confirm:

```bash
codex --version
```

Official docs: [learn.chatgpt.com/docs/codex/cli](https://learn.chatgpt.com/docs/codex/cli).

== GitHub Copilot

1. If you are a student, get Copilot Pro free through [GitHub Education](https://education.github.com); the [step-by-step guide](/tutorials/github-education) covers it.
2. Install [VS Code](https://code.visualstudio.com/).
3. In VS Code open **Extensions** (left sidebar), search **GitHub Copilot**, click **Install**.
4. Sign in with your GitHub account when asked.
5. Open the Copilot Chat panel (<kbd>Ctrl</kbd>+<kbd>Shift</kbd>+<kbd>I</kbd> on Windows and Linux, <kbd>Cmd</kbd>+<kbd>Shift</kbd>+<kbd>I</kbd> on a Mac) and switch it to **Agent** mode using the dropdown at the bottom of the chat box.
6. Pick a model from the model picker. Claude models are available here too.

There is no terminal command to install; the extension is the agent.

== OpenCode

Download the app from [opencode.ai](https://opencode.ai/), then add a provider. OpenRouter gives one key for many models, including free ones. Follow the app's own setup screen; the rest of this page applies unchanged.

:::

---

## First session

Agents work inside one folder at a time. Make an empty one and start the agent in it. The first start opens your browser to sign in.

:::tabs
== Claude Code

```bash
mkdir clawbio-lab
cd clawbio-lab
claude
```

== Codex

```bash
mkdir clawbio-lab
cd clawbio-lab
codex
```

== Copilot

In VS Code choose **File, Open Folder**, create a folder called `clawbio-lab`, open it, then open the Copilot Chat panel.

:::

To install ClawBio, paste this into the agent. It asks before it installs anything, so read what it says before you say yes.

```text
Install ClawBio with: pip install clawbio
```

### Let the agent know the skills exist

Once ClawBio is installed, any agent can run every skill through the `clawbio` command. To have the agent choose the right skill on its own:

- **Claude Code**: inside the session type `/plugin marketplace add ClawBio/ClawBio`, then `/plugin install clawbio`.
- **Codex, Cursor, VS Code, Zed**: each skill is a plain [Agent Skills](https://agentskills.io) folder. Copy the ones you want from `skills/` in the [repository](https://github.com/ClawBio/ClawBio) into `~/.agents/skills/`.

---

## Use it day to day

Work inside **Claude Code** with plain-English requests, or on the **command line** and in Python. [Using ClawBio](/usage) has every command.

:::tabs
== In Claude Code

<StepVideo name="using-claude-code" title="Using ClawBio inside Claude Code" :starts="[0, 14.2, 24.2, 36.4]">

1. **Install the plugin**

   Inside Claude Code, add the ClawBio marketplace, then install the plugin.

   ```text
   /plugin marketplace add ClawBio/ClawBio
   /plugin install clawbio
   ```

   > **Why this step**
   >
   > Installing it as a plugin means every ClawBio skill is ready whenever you open Claude Code, in any folder. A skill already holds the full instructions and the code it runs, so a short request is enough.

2. **Use a slash command**

   Type `/` to see shortcuts. `/run-demo` runs any skill on its built-in sample data.

   ```text
   /run-demo nutrigx
   ```

   > **Why this step**
   >
   > Slash commands are saved shortcuts. `/analyse` looks at a file and picks the right skill, `/list-skills` shows them all and `/run-demo` tries one safely on sample data.

3. **Analyse your own file**

   Point Claude at your file and say what you want. It asks before it runs anything.

   ```text
   /analyse ~/Downloads/my_23andme.txt
   ```

   > **Why this step**
   >
   > The skill's script reads and analyses the file on your computer. The Data handling page lists exactly what, if anything, leaves your machine.

4. **Ask follow-up questions**

   Keep going in plain English. Claude can run more skills on the same file.

   ```text
   Which of these results should I discuss with a pharmacist?
   ```

   > **Why this step**
   >
   > Reports are for research and education. Treat them as a starting point for a conversation with a clinician or pharmacist, not as a diagnosis.

</StepVideo>

== Command line

<StepVideo name="using-command-line" title="Using ClawBio on the command line and in Python" :starts="[0, 13.7, 25.8]">

1. **Try more demos**

   Every skill has a `--demo` mode. Run a few to see what they make.

   ```bash
   clawbio run nutrigx --demo
   clawbio run gwas-lookup --demo
   ```

   > **Why this step**
   >
   > Demos use public sample data, so they are safe to run anywhere and show you the shape of each report before you commit your own data.

2. **Run it on your own data**

   Give the skill your file with `--input` and choose where results go with `--output`.

   ```bash
   clawbio run pharmgx --input my_23andme.txt --output results/
   ```

   > **Why this step**
   >
   > Same skill, same checks, your data. Keeping each run in its own output folder makes it easy to compare results and to share exactly what you ran.

3. **Use it from Python**

   In a notebook or script, one call runs a skill and hands back the result.

   ```python
   from clawbio import run_skill
   result = run_skill("pharmgx", demo=True)
   ```

   > **Why this step**
   >
   > Handy when ClawBio is one step in a bigger analysis: the result comes back as data you can plot, filter or join with your other tables.

</StepVideo>

:::

---

## If something goes wrong

- **`command not found` right after installing.** Close the terminal and open a new one; the installer changed a setting the old window has not read.
- **On Windows the install line prints an error about `&&` or `irm`.** You are in the other shell. `PS C:\` means PowerShell, plain `C:\` means CMD. Use the PowerShell command above from PowerShell.
- **The agent says Python is missing.** Let it install Python; that is what step 1 of the prompt is for. If it asks which version, say 3.12.
- **The browser sign-in never opens.** Copy the URL the agent prints into a browser yourself.
- **You are asked for an API key.** You do not need one on a Claude or ChatGPT subscription. Press <kbd>Esc</kbd> and choose the sign-in-with-account option instead.

---

## Next steps

- [Run Your First Skill](/tutorials/run-your-first-skill): the ClawBio tutorial series starts here.
- [Variant Interpretation Workshop](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-variant-interpretation.ipynb): a real human genome in Google Colab, no install at all.
- [Skill Library](/skills/): every skill with its demo command.
