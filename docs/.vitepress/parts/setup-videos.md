<!-- markdownlint-disable MD041 -- included under the page's own heading -->

:::tabs
== Desktop app

<StepVideo name="setup-desktop-app" title="Setting up ClawBio in the Claude desktop app" :starts="[0, 6, 9.8, 14.6, 29.6, 37.7]">

1. **Download the Claude app**

   Go to [claude.com/download](https://claude.com/download) and download the app for your computer. It needs a paid Claude plan: Pro, Max, Team or Enterprise.

2. **Open it and sign in**

   Open Claude from Applications (Mac) or the Start menu (Windows), then sign in with your Claude account.

3. **Click Code**

   In the sidebar, click **Code**. This is Claude Code, the agent, with buttons instead of a terminal.

4. **Choose a folder**

   Under the prompt box, pick Local, then Open folder… and make a new empty folder called `clawbio-lab`. Claude works inside this one folder.

5. **Paste the prompt**

   Copy the prompt below, paste it into the box and press <kbd>Enter</kbd>.

   ```text
   Install ClawBio with: pip install clawbio
   ```

6. **Approve the install**

   Claude asks before it installs anything. Read it, then click Allow. When it finishes, ClawBio is ready to use.

</StepVideo>

== Mac terminal

<StepVideo name="setup-mac-terminal" title="Setting up ClawBio in the Mac terminal" :starts="[0, 7.5, 15.6, 23.1, 35.9, 42.7]">

1. **Open Terminal**

   Press <kbd>Cmd</kbd>+<kbd>Space</kbd>, type **Terminal** and press <kbd>Enter</kbd>.

2. **Install Claude Code**

   Copy the line below, paste it into Terminal with <kbd>Cmd</kbd>+<kbd>V</kbd>, and press <kbd>Enter</kbd>. Wait for it to finish.

   ```bash
   curl -fsSL https://claude.ai/install.sh | bash
   ```

3. **Check it worked**

   Close Terminal, open a new one, then type `claude --version`. You should see a version number.

   ```bash
   claude --version
   ```

4. **Make a folder and start Claude**

   Make an empty folder for your work, go into it and start Claude. The first time, your browser opens to sign in. Say yes.

   ```bash
   mkdir clawbio-lab
   cd clawbio-lab
   claude
   ```

5. **Paste the prompt**

   Copy the prompt below, paste it and press <kbd>Enter</kbd>.

   ```text
   Install ClawBio with: pip install clawbio
   ```

6. **Approve the install**

   Claude asks before it installs anything. Press <kbd>1</kbd> (Yes). When it finishes, ClawBio is ready to use.

</StepVideo>

== Windows terminal

<StepVideo name="setup-windows-terminal" title="Setting up ClawBio in Windows PowerShell" :starts="[0, 7.7, 15.8, 23.4, 36.1, 42.9]">

1. **Open PowerShell**

   Press the Windows key, type **PowerShell** and press <kbd>Enter</kbd>.

2. **Install Claude Code**

   Copy the line below, paste it into PowerShell with a right click or <kbd>Ctrl</kbd>+<kbd>V</kbd>, and press <kbd>Enter</kbd>.

   ```powershell
   irm https://claude.ai/install.ps1 | iex
   ```

3. **Check it worked**

   Close PowerShell, open a new one, then type `claude --version`. You should see a version number.

   ```powershell
   claude --version
   ```

4. **Make a folder and start Claude**

   Make an empty folder, go into it and start Claude. The first time, your browser opens to sign in. Say yes.

   ```powershell
   mkdir clawbio-lab
   cd clawbio-lab
   claude
   ```

5. **Paste the prompt**

   Copy the prompt below, paste it and press <kbd>Enter</kbd>.

   ```text
   Install ClawBio with: pip install clawbio
   ```

6. **Approve the install**

   Claude asks before it installs anything. Press <kbd>1</kbd> (Yes). When it finishes, ClawBio is ready to use.

</StepVideo>

:::
