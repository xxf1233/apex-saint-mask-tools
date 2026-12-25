# Publish this project to GitHub

The local folder is prepared as a Git repository. A public repository makes the code and documentation visible to everyone. This project does not include a license. Other users may view the files, but they do not receive permission to reuse or distribute the code.

## Create an empty GitHub repository

Create a repository named `apex-saint-mask-tools` or use another name you prefer. Do not ask GitHub to add a README, `.gitignore`, or license because this folder already contains its README and ignore rules.

## Commit and push

Open PowerShell in this folder.

```powershell
cd "C:\path\to\apex-saint-mask-tools"
git status --short
git add README.md requirements.txt .gitignore scripts docs
git diff --cached --check
git commit -m "Add APEX and SAINT mask tools"
git remote add origin https://github.com/USERNAME/apex-saint-mask-tools.git
git push -u origin main
```

Replace `USERNAME` with the GitHub account name and update the repository name if you chose another one. Git will ask you to configure a commit author if none is configured. Set `user.name` and `user.email` to the identity you want displayed in the commit history. Authenticate with GitHub when Git prompts you.

## Review the files before pushing

This project contains two Python scripts, requirements, and workflow documentation. It excludes raw diffraction frames, generated SFRM masks, `._am` outputs, previews, integration logs, and structure files. Run `git status --short` and `git diff --cached --name-only` before the first push to confirm the staged file list.
