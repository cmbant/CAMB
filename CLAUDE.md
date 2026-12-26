@AGENTS.md

Skills and agents are in ./.agents. Claude Code only finds them if `.claude` (not tracked) is a symlink to it:
`ln -s .agents .claude` in the repository root (done automatically in the devcontainer).
