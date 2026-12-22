# Best Practices for Using Claude Code at Tufts

For Tufts faculty, staff and students using Claude Code.

## 1. Use your Tufts account, not a personal one

- **Use the Tufts Claude license for all Tufts work.** Sign in with your tufts.edu email and choose the Tufts organization. Claude Code is included with Tufts Premium seats. If you have a Standard seat and need Claude Code, contact <datalab-support@elist.tufts.edu>.
- **Don't use free or personal Claude accounts (Free, Pro or Max) for Tufts work.** Anthropic's consumer terms cover those accounts, not Tufts' agreement. When the "help improve Claude" setting is on, your chats and Claude Code sessions on a personal account can be used to train future models and kept for up to five years. The Tufts license is under Anthropic's commercial terms, which don't use your data for model training by default.
- **Check which account you're using.** In Claude Code, run `/status` to see your account and organization. If it shows a personal account, run `/logout` and then `/login` with your Tufts account.

## 2. Protect your files and data

- **Start Claude Code in a project folder, never your home folder.** Claude can read and edit everything in the folder you start it from. If you start it in your home folder (`~`), it can reach all your documents, downloads and keys. Keep one folder for Claude work, with a subfolder for each project:

  ```text
  ~/claude/project1/
  ~/claude/project2/
  ```

  Then start Claude from inside the project:

  ```bash
  cd ~/claude/project1
  claude
  ```

- **Remember that commands can reach beyond that folder.** Claude's file tools stay inside your project folder, but shell commands it runs have the same access you do. Read each command before you approve it. Run `/sandbox` to add operating-system-level limits on commands.

- **Keep restricted and sensitive data out.** Everything Claude sees is sent to Anthropic as part of the conversation: your messages, every file it opens and the output of every command. Follow the [Tufts guidance for using AI](https://it.tufts.edu/guidance-using-ai-tufts). Don't use restricted data unless TTS has formally approved Claude for that use. That includes IRB-protected research data, student records (FERPA), health information (HIPAA) and personal identifiers such as Social Security numbers. For sensitive work, use the [Tufts local LLMs](https://go.tufts.edu/aitools).

- **Keep passwords, API keys and tokens out of the project folder.** Store them somewhere else, or set them as environment variables. Telling Claude "don't read my .env file" doesn't stop it; only permission settings do. If a `.env` file has to live in the project, block it in `.claude/settings.json`:

  ```json
  {
    "permissions": {
      "deny": [
        "Read(./.env)",
        "Read(./.env.*)",
        "Read(./secrets/**)"
      ]
    }
  }
  ```

  Treat this as a backstop, not a guarantee. Keeping secrets out of the folder is still the safest option.

## 3. Review everything Claude does

- **Approve each change yourself.** Don't turn on auto-accept, and never use `--dangerously-skip-permissions` (bypass mode). You may be surprised at what Claude tries to do.
- **Read what Claude writes.** You're responsible for it. If you're still learning to read code, ask Claude to explain each change in plain language before you accept it.
- **Check high-risk code line by line**, especially anything that touches logins and passwords, payments, permissions, or deleting or changing data.
- **Test before you rely on it.** Run new scripts on test data or in a test environment first, especially anything that touches shared systems, infrastructure or real records.
- **Check file permissions on scripts Claude creates**, especially config or automation scripts, so only the right people can read or run them.
- **Students: follow your course's AI policy.** If you're not sure what's allowed, ask your instructor.

## 4. Use git as your safety net

- **Use version control (git).** Git keeps a history of your files, so you can see what changed and go back. Commit each time something works.
- **Don't treat `/rewind` as a full undo.** It rolls back the conversation and Claude's own file edits, but it doesn't undo the effects of commands Claude ran, such as deleted files, installed packages or database changes. A git commit is the more reliable way to get your files back.
- **Do the commits and pushes yourself.** Let Claude change files on your computer, then review and adjust them, and commit and push to GitHub (or another remote) yourself.
- **Keep `.gitignore` tight.** Exclude logs, temp files, generated outputs and `.env` files.

## 5. Manage context and usage

- **`/clear`** starts a fresh conversation when you switch tasks. Your old conversation stays available through `/resume`.
- **`/compact`** summarizes a long conversation when the context is filling up, so you can keep going on the same task.
- **`/context`** shows what's taking up space in the context.
- **`/plan`** (or **Shift+Tab**) switches to Plan Mode. In Plan Mode, Claude explores and proposes a plan but won't edit files or run commands. Use it before big changes.
- **Choose the right model with `/model`.** Use Sonnet for everyday work and Opus for hard problems. Opus uses up your weekly limit faster.
- **Know your limits.** You have a 5-hour session limit and a weekly limit. Check them at <https://claude.ai/settings/usage>. `/clear` doesn't reset either one. If you hit a limit, wait for it to reset.
- **Don't use extra usage.** If Claude offers to keep going with extra usage or usage credits, decline: it bills Tufts. If waiting for the reset blocks important work, contact <kyle.monahan@tufts.edu>.

## 6. Good habits

- **Run `/init` in a new project.** It writes a `CLAUDE.md` file with your project's conventions, and Claude reads that file at the start of every session. Never put secrets in it.
- **Experiment.** Try different approaches. With regular git commits, you can always go back.
- **Document what you build.** Add comments or a README to anything you'll reuse or hand off. Future-you, your colleagues and auditors will appreciate it.

## Resources

- [Guidance for Researchers (draft)](https://tufts.box.com/s/137tb2wjafo7mc4pirqajiuyv7b3jqqr)
- [Tufts local LLMs](https://go.tufts.edu/aitools)
- [Tufts guidance for using AI](https://it.tufts.edu/guidance-using-ai-tufts)
- [Tufts Guidelines for Use of Generative AI Tools](https://it.tufts.edu/guidelines-use-generative-ai-tools)
- [Claude Code permissions](https://code.claude.com/docs/en/permissions)
- [Claude Code commands](https://code.claude.com/docs/en/commands)
- [Claude Code data policies](https://docs.claude.com/en/docs/claude-code/data-usage)
- [Team and Enterprise usage limits](https://support.claude.com/en/articles/9267304-about-team-and-enterprise-plan-usage)
