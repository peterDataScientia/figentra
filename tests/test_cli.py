import subprocess
import sys
from figentra.cli import main
from figentra import __version__


def test_version():
    result = subprocess.run([sys.executable, "-m", "figentra", "--version"],
                            capture_output=True, text=True, check=True)
    assert __version__ in result.stdout


def test_doctor_info(capsys):
    assert main(["doctor"]) == 0
    assert "Matplotlib:" in capsys.readouterr().out
    assert main(["info"]) == 0
    assert "dpi" in capsys.readouterr().out


def test_diagrams(tmp_path):
    csv = tmp_path / "tasks.csv"
    csv.write_text("label,start,duration\nResearch,0,2\nWriting,1,3\n")
    for args in (["gantt", str(csv)], ["venn", "A", "B", "C"],
                 ["workflow", "A", "B"], ["demo"]):
        assert main(args + ["--output-dir", str(tmp_path), "--formats", "svg"]) == 0
        assert (tmp_path / (args[0]+".svg")).stat().st_size > 0


def test_invalid_csv(tmp_path):
    csv = tmp_path / "bad.csv"
    csv.write_text("label,start,duration\nResearch,0,-1\n")
    assert main(["gantt", str(csv)]) == 1
