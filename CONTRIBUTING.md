# Contributing to UKIS-LandslideSusceptibilityBavaria

Thanks for your interest in this repository! It contains the research code behind the paper *Landslide susceptibility mapping with explainable AI techniques: Evidence from Bavaria, Germany*. Its main purpose is to make the published results transparent and reproducible.

That said, contributions are welcome, for example:

- bug reports, or fixes for errors in the code,
- making the workflow easier to run on other systems,
- improvements to the documentation,
- questions about the method or how to run the scripts.

If you want to build on the workflow, feel free to fork it, and please cite the paper (see the [README](README.md)).

 - [Code of Conduct](#coc)
 - [Found a Bug or Have a Question?](#issue)
 - [Submitting a Pull Request](#submit-pr)
 - [Commit Message Guidelines](#commit)
 - [Signing the CLA](#cla)

## <a name="coc"></a> Code of Conduct
Help us keep UKIS open and inclusive. Please read and follow our [Code of Conduct][coc].

## <a name="issue"></a> Found a Bug or Have a Question?
If you find a bug or something is unclear, please [open an issue][issues] in our [GitHub repository][github]. Before you do, have a look at the existing issues, maybe your question has already been answered.

Please note that the input data are not part of this repository and have to be downloaded from the original providers (see the [README](README.md)). We cannot share the data or the intermediate files.

## <a name="submit-pr"></a> [Submitting a Pull Request](https://opensource.guide/how-to-contribute/#opening-a-pull-request) (PR)
Before you submit a Pull Request, please consider the following:

- Search GitHub for an open or closed PR that relates to your submission, so that you don't duplicate effort.
- For anything larger than a small fix, please open an issue first and describe what you want to change.
- **Please sign our [Contributor License Agreement (CLA)](#cla) before sending PRs.**
  We unfortunately cannot accept code without this. Make sure you sign with the email address you use for your commits.

#### Getting started
1. [Fork](https://docs.github.com/en/get-started/quickstart/fork-a-repo) the repository and check that your name and e-mail are [set in the Git configuration](https://docs.github.com/en/account-and-profile/setting-up-and-managing-your-personal-account-on-github/managing-email-preferences/setting-your-commit-email-address).

2. Clone your fork and add the original repository as upstream remote:
    ```shell
    git clone https://github.com/<username>/UKIS-LandslideSusceptibilityBavaria.git
    cd UKIS-LandslideSusceptibilityBavaria
    git remote add upstream https://github.com/dlr-eoc/UKIS-LandslideSusceptibilityBavaria.git
    ```

3. Create a new branch for your changes:
    ```shell
    git checkout main
    git pull upstream main
    git checkout -b my-fix-branch main
    ```

4. Make your changes and commit them with a descriptive [commit message](#commit). Please keep the style of the existing scripts (numbered workflow steps, paths read from `config.yml`, no hard-coded personal paths).

5. Push your branch to your fork on GitHub:
    ```shell
    git push origin my-fix-branch
    ```

6. [Open a Pull Request](https://docs.github.com/en/pull-requests/collaborating-with-pull-requests/proposing-changes-to-your-work-with-pull-requests/creating-a-pull-request-from-a-fork) to `UKIS-LandslideSusceptibilityBavaria:main`. If we suggest changes, make the updates and push them to the same branch.

After your Pull Request is merged, you can delete your branch.

## <a name="commit"></a> Commit Message Guidelines
A commit message should be short and descriptive and say what kind of change was made, for example:

* **fix**: a bug fix
* **docs**: documentation only changes
* **refactor**: a code change that neither fixes a bug nor changes the results
* **build**: changes to the R environment or other dependencies (e.g. `renv.lock`)

If your commit closes an issue, you can [reference it with a keyword](https://docs.github.com/en/issues/tracking-your-work-with-issues/linking-a-pull-request-to-an-issue) (e.g. `fix: correct GRASS path on Linux, closes #3`).

## <a name="cla"></a> Signing the CLA

Please sign our Contributor License Agreement (CLA) before sending pull requests. For any code changes to be accepted, the CLA must be signed. It's a quick process, we promise! We'll need you to [print, sign, scan and then email, fax or mail the form][cla].

<hr>

  If you have more than one Git identity, you must make sure that you sign the CLA using the primary email address associated with the ID that was used for commits to the UKIS repository. Git identities can be associated with more than one email address, and only one is primary. Here are some links to help you sort out multiple Git identities and email addresses:

  * [Setting your commit email address in Git](https://docs.github.com/en/account-and-profile/setting-up-and-managing-your-personal-account-on-github/managing-email-preferences/setting-your-commit-email-address#setting-your-commit-email-address-in-git)
  * [About commit email addresses](https://docs.github.com/en/account-and-profile/setting-up-and-managing-your-personal-account-on-github/managing-email-preferences/setting-your-commit-email-address#about-commit-email-addresses)
  * [Blocking command line pushes that expose your personal email address](https://docs.github.com/en/account-and-profile/setting-up-and-managing-your-personal-account-on-github/managing-email-preferences/blocking-command-line-pushes-that-expose-your-personal-email-address)

  Note that if you have more than one Git identity, it is important to verify that you are logged in with the same ID with which you signed the CLA, before you commit changes.

<hr>

[github]: https://github.com/dlr-eoc/UKIS-LandslideSusceptibilityBavaria
[issues]: https://github.com/dlr-eoc/UKIS-LandslideSusceptibilityBavaria/issues
[cla]: DLR_Individual_Contributor_License_Agreement_UKIS.pdf
[coc]: CODE_OF_CONDUCT.md
