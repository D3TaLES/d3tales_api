import pytest

from d3tales_api.Workflows.wtuning import WtuningJob


@pytest.mark.unit
@pytest.mark.parametrize("scheme", ["__import__('os').system('false')", "", None])
def test_unknown_tuning_scheme_is_rejected(scheme):
    with pytest.raises(ValueError, match="scheme must be one of"):
        WtuningJob(scheme=scheme)


@pytest.mark.unit
def test_tuning_reports_failed_gaussian_subprocess(monkeypatch):
    class FailedProcess:
        def wait(self):
            return 1

    monkeypatch.setattr("d3tales_api.Workflows.wtuning.Popen", lambda args: FailedProcess())
    with pytest.raises(RuntimeError, match=r"exit status 1.*neutral\.gjf.*neutral\.log"):
        WtuningJob.gauss_run("neutral.gjf", "g16")


@pytest.mark.unit
def test_tuning_reports_abnormally_terminated_gaussian_log(tmp_path):
    log = tmp_path / "neutral.log"
    log.write_text("Error termination\n")
    with pytest.raises(RuntimeError, match=r"neutral\.log.*Normal termination"):
        WtuningJob.omega_extract(str(log))


@pytest.mark.unit
def test_tuning_preserves_pyscf_resource_attributes():
    job = WtuningJob(nproc=6, mem=48)
    assert (job.nproc, job.mem) == (6, 48)
    assert job.link0_params == {"%mem": "48GB", "%nprocshared": "6"}


@pytest.mark.unit
def test_tuning_memory_with_units_is_not_duplicated():
    job = WtuningJob(mem="8GB")
    assert job.link0_params["%mem"] == "8GB"
