# LibreXPS for scripts and AI agents

`librexps-cli` checks and fits files without a window (`librexps-cli` alone lists the options). The open window is driven with
`librexps-cli --remote COMMAND [arguments]`.

## Driving the window

The window listens on a local socket (same user, same computer only). Every button, menu entry, box and table has its command, and what a
command does is seen in the window as if done by hand. Answers are JSON: `"ok":true` with the result, or `"ok":false` with `error` and,
where the program has a question, `choices`. Exit code: 0 done, 1 refused, 2 no window. The window opened first has the socket; a second one says so.
`LIBREXPS_REMOTE` sets another socket name for both.

    librexps-cli --remote help                      # all commands, arguments, examples
    librexps-cli --remote open sample.xlsx          # paths are relative to where you stand
    librexps-cli --remote page Fit                  # starts the fit
    librexps-cli --remote fit wait 300              # answers when it is done; "ok":false when the time is up
    librexps-cli --remote state                     # files, sample, page, line, model, verdicts, messages, busy
    librexps-cli --remote tab "C 1s"
    librexps-cli --remote answers                   # verdict, text, what to do
    librexps-cli --remote table                     # columns, units, rows
    librexps-cli --remote peak set 2 position 286.4 # N as in the table; a number is a fixed value
    librexps-cli --remote fit wait
    librexps-cli --remote save fit.json             # an existing file is a question: add --replace
    librexps-cli --remote picture window.png

- Changes of peaks, background, range and model return at once with `"busy":true`: then `fit wait`. One change at a time; `undo` takes back the last.
- Report what `answers` says together with a number: an amount marked "do not report" is no result.
- The commands are listed once, in `src/gui/remote.cpp`. A new control needs its `commands` property there; the test `window-remote` fails without it.
