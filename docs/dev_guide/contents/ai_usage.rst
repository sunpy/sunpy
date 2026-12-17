.. _ai_usage:

********
AI Usage
********

Core Principle for the Use of AI in Contributions
=================================================
SunPy is a community-driven project that develops and maintains scientific software for solar physics research.
A key part of the project is building and supporting a collaborative community around that software.
Contributing to the SunPy project requires human judgment, contextual understanding, and familiarity with the SunPy project's structure and goals.

The SunPy project will accept the responsible use of AI-assisted tools by both contributors and maintainers.
These tools can be valuable aids for exploration, debugging, documentation, and code improvement, especially for researchers and students developing their software skills.
We welcome meaningful contributions from people of all backgrounds, including those outside solar physics.

However, AI cannot replace human understanding and should not disproportionately shift the effort of validating contributions onto the project maintainers.
We do not welcome issues or pull requests automatically created by AI agents.
These include unsolicited bug fixes or minor improvements submitted without a clear understanding of why they are needed or how they benefit the SunPy project user community.
Furthermore, **technical correctness alone does not guarantee acceptance.**
Finding and fixing a bug does not automatically make a contribution valuable to this project.
In short, **any contribution should be worth more to the project than the effort required to review and maintain it.**

Non-Compliance
==============
Maintainers may close issues or pull requests that do not meet these expectations, including technically correct changes that provide insufficient value to the SunPy project or its users.

All pull requests **must** include the AI Assistance Disclosure checklist (listed below) in their description

.. literalinclude:: /../.github/PULL_REQUEST_TEMPLATE.md
    :lines: 33,42-49

This is automatically added to the pull request description when you open a pull request.
If it is not automatically added to the pull request description (e.g. if using the GitHub API), then the contributor is responsible for manually adding the above checklist to the pull request description.
Pull requests which fail to complete the AI Assistance Disclosure checklist **will be marked as draft and will not be reviewed until the checklist is completed**.
Pull requests which remove the AI Assistance Disclosure checklist entirely **may be immediately closed without a review**.
Removing or failing to complete this checklist may be deemed a form of non-compliance.

Repeated non-compliance may be considered a `code of conduct <https://sunpy.org/coc/>`__ violation.

.. _ai_usage_new_contributors:

Pull Request from New Contributors
==================================
Like many open source projects, SunPy has seen a sharp increase in pull requests that are generated largely or entirely by AI tools.
These often come from accounts with no prior involvement in the project, address problems that no user has reported, and are submitted by authors who cannot explain or follow up on the changes.
Each one still takes time for a maintainer to read, assess, and respond to, and that time comes from a small team of mostly volunteers.

To protect that time, while still welcoming genuine new contributors, **pull requests from first-time contributors are automatically closed and the author is asked to introduce themselves before the pull request is considered**.
This is not a judgement on the quality of your work, and it is not a rejection.
It gives us a chance to get to know you and to understand why the change matters to you, which is the human context that automated submissions lack.

If your pull request has been closed in this way, please join the `SunPy new contributors chat <https://matrix.to/#/#sunpy-new-contributors:openastronomy.org>`__ and post:

* A brief introduction to yourself, including your background and what interests you about SunPy.
* A link to your pull request, and how the bug or missing feature it addresses affects your work.

A maintainer will then take a look and, if the contribution follows this policy, reopen your pull request.
You are also welcome, and encouraged, to introduce yourself, or to open an issue to discuss your idea, *before* opening a pull request.

Once you have had 3 pull request merged in the SunPy GitHub organization, you will be added to our contributor allowlist (updated weekly) and your future pull requests will not be closed automatically.
Members of the SunPy organization, and contributors already known to the community, are not affected.

Responsible Uses of AI
=======================
Contributions should be prepared with the expectation that they must be worth more to the project than the effort required to review it.
This includes, but is not limited to:

* Initial code review and discussion
* Follow-up review cycles and revisions
* Testing, validation, and debugging
* Long-term maintenance and user support

**AI assistance does not reduce the expected level of contributor effort.**
Submissions that require maintainers to spend significant time understanding, validating, or correcting work that the contributor has not fully reviewed or understood place an unfair burden on already scarce project resources.
Regardless of whether AI tools are used, the human contributor remains the clear owner of their contribution and is responsible for:

* Understanding and being able to explain all changes
* Ensuring, to the best of their ability and knowledge, correctness, scientific validity, and reproducibility
* Following sunpy’s :ref:`coding-standards`, :ref:`docs_guidelines` style, and design principles
* Addressing review feedback in a timely and constructive manner
* Ensuring copyrighted material does not appear in their contributions

Maintainers may also use AI tools to assist with review, triage, or debugging, but this does not replace the need for human judgment, project knowledge, and accountability.

Examples of appropriate use:
----------------------------
* A contributor uses AI to help diagnose a failing test or isolate a bug in a pull request they authored and understand
* A contributor uses AI to help improve or reword PR summaries and or comments they have written
* AI is used to suggest improvements to documentation, error messages, or small refactors, followed by careful human verification.
* Maintainers use AI tools to summarize discussions, explore alternative implementations, or assist in reviewing well-scoped, clearly explained changes.

Examples of inappropriate use:
------------------------------
* Using AI to automatically search SunPy's codebase for bugs, minor fixes, or refactoring opportunities primarily for the purpose of generating issues or pull requests.
* Submitting AI-generated issues without independently verifying the problem or understanding its relevance to SunPy.
* Submitting unsolicited AI-generated pull requests without understanding why the change is needed or how it benefits users.
* Generating an entire pull request directly from an issue description and submitting it with minimal human understanding or validation.
* Pasting AI generated text in the description of issues, PRs or in comments.
* Using AI-generated changes as a substitute for learning the codebase or engaging with review feedback.
* Expecting maintainers to serve as the primary filter for correctness, design decisions, or AI hallucinations.
* Passing off AI generated content as created by a human

Transparency and Sustainable Collaboration
==========================================
Contributors should be transparent about AI assistance and be prepared to explain how AI tools were used and how the resulting work was validated.
Transparency supports trust, effective collaboration, and sustainable maintenance.

The purpose of this policy is to support meaningful contributions while discouraging low-value, opportunistic, or automated submissions.
AI tools can assist contributors, but they must not replace genuine understanding of the project or place an unreasonable burden on maintainers.

This document may evolve over time as generative AI tooling and community expectations change.
Contributors should refer to the latest version when preparing contributions.
This document was inspired by many other open source projects AI usage polices and documents such as `scikit-learn`_ and `LLVM`_.

.. _scikit-learn: https://scikit-learn.org/dev/developers/contributing.html#automated-contributions-policy
.. _LLVM: https://llvm.org/docs//AIToolPolicy.html
