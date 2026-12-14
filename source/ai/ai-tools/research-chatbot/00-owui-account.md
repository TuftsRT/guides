# Managing Your Open WebUI Account

By Ryan Veiga, Data Science Specialist

<!-- TODO: Intro — what this page covers and who it is for. -->

## What is an Open WebUI account?

[Open WebUI](https://docs.openwebui.com/) is an open-source web interface for chatting with large language models (LLMs). The Research Chatbot and other AI tools on the Cluster use Open WebUI as their chat interface. Like most websites, Open WebUI requires you to log in with an account before you can use it.

Your Open WebUI account is **separate from your HPC account**. Your HPC account (your Tufts username and password) lets you log into the Cluster and Open OnDemand. Your Open WebUI account lets you log into the chat interface once an AI tool is running. You create the Open WebUI account yourself the first time you open an AI tool, and you choose its name, email address, and password.

Your Open WebUI account is stored on the Cluster, not with an outside company. Open WebUI saves your account details, along with your chat history and settings, on Tufts servers. Nothing you enter is sent to the internet. Because your chats are saved to your account, you can come back to past conversations each time you log in.

## Creating your account

You create your Open WebUI account the first time you open an AI tool, such as the Research Chatbot. You only need to do this once.

1. **Launch the AI tool.** In [Open OnDemand](https://ondemand-prod.pax.tufts.edu/), select the AI tool from the **Interactive Apps** menu, choose your session settings, and click **Launch**. For the Research Chatbot, see [Using the Research Chatbot](ollama-owui.md) for recommended settings.
1. **Connect to the tool.** When your session is ready, click **Connect to Ollama**. Open WebUI opens in a new browser tab.
1. **Start sign-up.** On the welcome screen, click **Get started**.
1. **Fill in your account details.**
   - **Name:** The name Open WebUI shows in the chat interface. Any name works.
   - **Email:** You will use this email to log in. We recommend your Tufts email address so it is easy to remember. Open WebUI does not send you any email, and this address is not shared outside the Cluster.
   - **Password:** Choose a password you will remember. It does not need to match your Tufts password, and we recommend that it doesn't.
1. **Create the account.** Click **Create Admin Account**. You are logged in and can start chatting.

```{note}
Open WebUI calls this an "admin" account because you are the first and only user of your own copy of Open WebUI. It does not give you any special access to the Cluster or to other users' data.
```

```{attention}
**Put your Open WebUI password somewhere you won't lose it.** Recovering your chats or resetting your password can be challenging, especially for beginner users.
```

## Logging in

After you create your account, you log in with it each time you start a new AI tool session.

1. **Launch the AI tool.** In [Open OnDemand](https://ondemand-prod.pax.tufts.edu/), select the AI tool from the **Interactive Apps** menu, choose your session settings, and click **Launch**.
1. **Connect to the tool.** When your session is ready, click **Connect to Ollama**. Open WebUI opens in a new browser tab.
1. **Sign in.** Enter the **email** and **password** you chose when you created your Open WebUI account, then click **Sign in**. Your past chats appear in the sidebar on the left.

```{tip}
Log in with your Open WebUI email and password, **not** your Tufts username and password. These are two separate accounts. See [What is an Open WebUI account?](#what-is-an-open-webui-account) for details.
```

If Open WebUI shows a welcome screen with **Get started** instead of a sign-in form, it could not find your existing account. This happens if your `open-webui` folder was moved, renamed, or deleted. Creating a new account at this point starts you over with no chat history.

If you can't remember your password, see [Forgotten Passwords](#forgotten-passwords).

## Forgotten Passwords

Open WebUI on the Cluster has no "Forgot password?" link, and Research Technology staff cannot look up or reset your Open WebUI password for you. Your account lives in a folder named `open-webui` in your own home directory, so you can fix the problem yourself in one of two ways.

### Option 1: Start over with a new account

This option deletes your Open WebUI data folder. The next time you open an AI tool, Open WebUI starts fresh and asks you to create a new account.

```{warning}
**This permanently deletes all of your chat history and settings.** You will start over as a new user, and your old chats cannot be recovered. If you want to keep your chats, use [Option 2](#option-2-advanced-recover-your-account) instead.
```

1. **Stop any running AI tool.** In Open OnDemand, open **My Interactive Sessions** and click **Delete** on any running AI tool session.

1. **Find the `open-webui` folder.** It is usually in your home directory:

   ```text
   /cluster/home/your_utln/open-webui
   ```

   Replace `your_utln` with your Tufts username.

1. **Delete the folder.** Do one of the following:

   - In Open OnDemand, open **Files > Home Directory**, select the `open-webui` folder, and click **Delete**.

   - In a terminal on the Cluster, run:

     ```bash
     rm -rf ~/open-webui
     ```

1. **Create a new account.** Launch the AI tool again and follow the steps in [Creating your account](#creating-your-account).

```{tip}
If you are not sure you want to lose your chats, rename the folder instead of deleting it, for example to `open-webui-old`. Open WebUI will still start fresh, and you can later recover your old chats from the renamed folder with the tool in Option 2.
```

### Option 2 (Advanced): Recover your account

If you want to keep your chat history, you can use the [owui-recovery](https://github.com/RVeigaTufts/owui-recovery) command-line tool. It reads your Open WebUI data folder directly, without logging in, and can:

- **Reset your password**, so you can log back in to your existing account with all of your chats.
- **Export your chats** to files you can read or import into a new account.

To use it, go to the [owui-recovery repository](https://github.com/RVeigaTufts/owui-recovery) and follow the instructions in its README. Stop any running AI tool session before you reset your password.

```{note}
This option is meant for users who are comfortable with the following:
- Logging in to the Cluster and working in a Linux terminal, either over SSH or with **Clusters > Tufts HPC Shell Access** in Open OnDemand
- Running basic shell commands and working with file paths (for example, `cd`, `ls`, and `~/open-webui`)
- Installing a Python package with `pip`

If you are not comfortable with these, use Option 1 or [contact Research Technology](#getting-help) for help.
```

## Getting help

If you have questions about your Open WebUI account, or you get stuck recovering it, email Research Technology at <tts-research@tufts.edu>. To help us help you faster, include:

- Your Tufts username
- Which AI tool you were using (for example, the Research Chatbot)
- What you were trying to do and any error messages you saw

```{note}
Research Technology staff cannot see or reset your Open WebUI password. We can help you work through the steps in [Forgotten Passwords](#forgotten-passwords).
```
