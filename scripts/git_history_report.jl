#!/usr/bin/env julia

using SwingbyChallenge

path = write_git_history_report(output_path="git_history.md")
println("Markdown report created: $(path)")
