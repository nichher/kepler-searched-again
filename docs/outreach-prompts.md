# Ready-to-paste prompts for the outreach work

Rules for every prompt: say "signal of interest" or "candidate"; never "planet", "discovery" or
"found a planet" until the survey-wide checks pass. No artist's drawing of a planet: the real data
is the picture. Anything posted outside the repo goes to Nick first.

## 1. VS Code Copilot: polish the results page (branch `outreach`)

Check out branch `outreach` of nichher/kepler-tps-rewrite. Open site/index.html (the public results
page) and site/assets/. Improve it for two readers: a working exoplanet scientist and a curious
member of the public. Keep every number and every status sentence exactly as written, and keep the
wording rule: these are "signals of interest", never planets or discoveries. Do: (1) make the page
read well on a phone (single column under 700 px, images full width, table scrolls sideways);
(2) add a sticky table of contents on wide screens; (3) add alt text to every figure that says what
it shows in data terms; (4) check colour contrast meets WCAG AA; (5) keep it one static file with no
build step and no external scripts or trackers. Do not change tools/, scripts/ or any data. Commit
to `outreach` with a short message.

## 2. VS Code Copilot: README first screen (branch `outreach`, after `readme-update` merges)

Check out branch `outreach`. Read docs/readme-top-proposal.md. Once branch `readme-update` has been
merged into `nasa-gpu`, merge `nasa-gpu` into `outreach`, then replace the README.md opening (title
down to "## Executive summary") with the text between the ---8<--- lines of that proposal, keeping
everything below it unchanged. Check that every link and image path resolves on GitHub. Do not
reword the status box. Commit to `outreach`.

## 3. OpenRouter (image model): background for the social card, under $2

Make a 1200x630 abstract background image for a science project card. Deep navy to black, a faint
field of small stars, and one thin, glowing gold horizontal line across the lower third that dips
very slightly once near the centre, like a light curve with a tiny transit dip. No planets, no
spacecraft, no telescope, no text, no logos, no NASA imagery. Leave the left 60% calm and dark so
white text can sit on it. Photographic, quiet, not sci-fi.

## 4. OpenRouter (image model): video title card, under $2

Make a 1920x1080 still: the Kepler field of view drawn as 21 faint square outlines on a dark star
field in the constellations Cygnus and Lyra, seen as a wide night sky. No spacecraft, no planets,
no text. Muted, accurate-looking, documentary style. Label the image "illustration" if you add any
caption.

## 5. OpenRouter (text model, a second opinion): check the claims, about $0.50

You are a sceptical exoplanet referee. Read site/index.html and candidates/README.md on branch
`outreach` of github.com/nichher/kepler-tps-rewrite. List every sentence a referee would object to,
why, and a fairer wording. Then list the three tests you would want before the KIC 7287677 24.25-day
signal could be called a planet candidate. Be blunt and short.
