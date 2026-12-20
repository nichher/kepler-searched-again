PypeIt (keck_hires, det 2) calibrations for public Keck/HIRES nights of RV standard stars
(HD 185144, HD 10700, HD 9407, HD 75732), run on free GitHub runners. Trigger manually:
`gh api -X POST repos/<owner>/<repo>/actions/workflows/hires-calib.yml/dispatches -f ref=hiresrv-calib -f inputs[indices]='[0,1,2]'`.
Outputs are 2-day artifacts (calib_<night>.tgz). jobs.json lists only public KOA frame IDs.
