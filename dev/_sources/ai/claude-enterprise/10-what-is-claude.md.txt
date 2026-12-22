# What are Claude, Claude Cowork, and Claude Code?

Anthropic offers three related products, all available through one shared license. They differ in how much they do on their own:

- **Claude** is a conversation. You ask, it answers, and you decide what to do with the answer.
- **Claude Cowork** and **Claude Code** are *agentic*. An agentic tool takes a series of actions on its own to finish a task, such as opening files, editing them, or running code, instead of only replying in a chat. You describe the goal, and it works through the steps while you review the results.

## Which One Should I Use?

| I want to...                                                       | Use           |
| ------------------------------------------------------------------ | ------------- |
| Draft, edit, or summarize text                                     | Claude        |
| Ask questions about a paper or a document I upload                 | Claude        |
| Brainstorm research questions or study designs                     | Claude        |
| Pull information out of a folder of PDFs into a spreadsheet        | Claude Cowork |
| Organize, rename, or sort many files                               | Claude Cowork |
| Produce a report or slides from a set of source files              | Claude Cowork |
| Write, debug, or explain analysis code                             | Claude Code   |
| Convert a script from one language to another, such as R to Python | Claude Code   |
| Write or fix a Slurm job script for the HPC cluster                | Claude Code   |

## Claude

Claude is Anthropic's AI assistant. It is available in a web browser at [claude.ai](https://claude.ai), in a [desktop app](https://claude.ai/download), and in mobile apps. Use it to write, summarize, analyze uploaded documents and data, and brainstorm. Projects keep related chats and reference files together, so Claude has the right background each time you return to a topic.

Research examples:

- Upload several papers and ask Claude to compare their methods and findings for a literature review.
- Paste a draft grant aim and ask for feedback on clarity and scope.

## Claude Cowork

Cowork lets Claude carry out multi-step tasks across your files and tools. You give it access to a folder and describe a task. It then works through the steps for you, such as reading documents, pulling out information, and producing reports or spreadsheets. Cowork is part of the Claude desktop, web, and mobile apps. See Anthropic's [Getting started with Cowork](https://support.claude.com/en/articles/13345190-getting-started-with-cowork) guide.

Research examples:

- Point Cowork at a folder of interview transcripts and ask for a spreadsheet of themes with supporting quotes.
- Ask Cowork to turn a folder of meeting notes into a single progress report.

## Claude Code

Claude Code is an agentic coding tool. It runs in your terminal, in IDEs such as VS Code, in the desktop app, and on the web. It reads your code, edits files, runs commands, and helps you write, debug, and document research code. See Anthropic's [Claude Code overview](https://code.claude.com/docs/en/overview).

Research examples:

- Ask Claude Code to clean and reshape a messy survey dataset, then write a script that reproduces the steps.
- Ask it to explain an inherited analysis pipeline and add comments and a README.

## Use Agentic Tools Safely

Cowork and Claude Code can read and change files on your computer, so they need more care than a chat:

- Give them access only to the folder you are working in. Do not allow these tools broad access to all the data on your computer or to institutional systems.
- Check the classification of your data before you point either tool at it. See the data rules in [What is the Tufts Enterprise License?](20-enterprise-license.md)
- Review changes before you keep them, and keep your work under version control or backed up.
- Read Anthropic's guide to [using Cowork safely](https://support.claude.com/en/articles/13364135-using-cowork-safely).

## Other AI Tools

Depending on your needs, Claude may or may not be your first choice. You may also consider the following options for AI tools available at Tufts. For more information, see the [Tufts TTS guide to AI Tools.](https://it.tufts.edu/ai/generative-ai-tools)

### Tufts HPC AI Tools

Research Technology also runs open-source AI models on the Tufts HPC cluster, through the [Research Chatbot](../ai-tools/ollama-owui.md) and the [LLM API](../ai-tools/serve-llm-api.md). Those models run entirely on Tufts hardware. Consider them when your data must stay on Tufts systems.

### Copilot

Tufts users may also use Microsoft Copilot with a Tufts license. This may include both chat and agentic capabilities, depending on the level of the user's license. This may be particularly useful for users who want AI capabilities integrated with their Microsoft 365 account (including Outlook, Teams, and Office Suite). For more information, see the Tufts Technology Service page on [Microsoft Copilot](https://it.tufts.edu/guides/microsoft-copilot).
