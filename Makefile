phase0-teacher:
	.venv-teacher/Scripts/python.exe -I src/phase0_teacher.py .
phase0-audit:
	.venv/Scripts/python.exe -I src/phase0_audit_open.py .
	.venv/Scripts/python.exe -I src/phase0_scg.py .
	.venv/Scripts/python.exe -I src/phase0_scg_extra.py .
	.venv/Scripts/python.exe -I src/phase0_sjlife_pair.py .
