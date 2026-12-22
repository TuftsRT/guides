# Ways to Access Claude

All three methods below use the Claude account that has your Tufts Enterprise License seat. See [Obtaining a License and Setting up an Account](30-obtaining-license.md).

## Using Claude in the Desktop App

For first-time Claude users and any users who prefer a Graphical User Interface (GUI), the Claude desktop app is the easiest way to use all three Claude products in one place:

- **Chat** for conversations with Claude
- **Cowork** for multi-step tasks on your files
- **Code** for Claude Code.

More advanced users, especially those performing coding tasks, may prefer to use Claude Code via the command line interface (CLI) or with the Claude Code extension in VS Code.

To get started:

1. Download the app from [claude.ai/download](https://claude.ai/download) for macOS or Windows. A Linux version for Ubuntu and Debian is [in beta](https://code.claude.com/docs/en/desktop-linux).
1. Install and open the app, then sign in.
1. Choose the **Chat**, **Cowork**, or **Code** tab. In Cowork and Code, choose the folder Claude should work in. Pick the narrowest folder that holds what the task needs.

## Using Claude Code in VS Code

The Claude Code extension for [Visual Studio Code](https://code.visualstudio.com/) (version 1.94.0 or later) adds a chat panel beside the files you're working on, so you can review Claude's edits in the editor. It works with python scripts and Jupyter notebooks, as well as scripts written in other programming languages. R users may find it convenient to program in VSCode to take full advantage of the interactive environment and integration with Claude Code.

1. In VS Code, open the Extensions view with `Ctrl+Shift+X` (Windows and Linux) or `Cmd+Shift+X` (Mac).
1. Search for **Claude Code** and install the extension published by Anthropic.
1. Open a project folder and any file, then click the Claude icon, an orange starburst, at the top right of the editor.
1. Click **Claude.ai subscription** and finish signing in in your browser.

## Using Claude Code on the Command Line

The command-line version of Claude Code runs in a terminal. It has every Claude Code feature and works well for scripting and automation.

1. Install Claude Code. On macOS, Linux, or WSL, run:

   ```bash
   curl -fsSL https://claude.ai/install.sh | bash
   ```

   In Windows PowerShell, run:

   ```powershell
   irm https://claude.ai/install.ps1 | iex
   ```

   On Windows, also install [Git for Windows](https://git-scm.com/downloads/win).

1. Open a new terminal, move to your project folder, and start Claude Code:

   ```bash
   cd /path/to/your/project
   claude
   ```

1. On first use, choose your Claude subscription account and finish signing in in your browser.

Type `/help` in a session to see available commands.

## Choose a Permission Mode

In the Code tab, VS Code, and the command line, the permission mode controls whether Claude asks before it edits files or runs commands. While you're learning the tool or working with important data, use **Manual** mode so Claude asks first. VS Code starts new conversations in auto mode, so switch modes before you begin. On the command line, press `Shift+Tab` to switch. (Note that depending on your user and organizational security settings, auto mode may be disabled by default.)

For more information, see the [official documentation on permission modes.](https://code.claude.com/docs/en/permission-modes)

## More Information and Tutorials

[Claude Academy tutorials](https://academy.claude.com/tutorials) on the Claude website cover Chat, Cowork, and Claude Code step by step. For details on each way to access Claude Code, see Anthropic's guides to the [desktop app](https://code.claude.com/docs/en/desktop-quickstart), [VS Code](https://code.claude.com/docs/en/vs-code), and the [command line](https://code.claude.com/docs/en/quickstart).
