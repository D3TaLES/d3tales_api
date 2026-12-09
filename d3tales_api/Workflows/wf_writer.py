from fireworks import Workflow
from d3tales_api.Workflows.Fireworks import (
    Energy,
    InitializeMolecule,
    MolOpt,
    Optimization,
    TDDFT,
    WTuning,
)


def _tagged_kwargs(kwargs, suffix=""):
    tagged = dict(kwargs)
    name_tag = tagged.pop("name_tag", "")
    tagged["name_tag"] = name_tag + suffix
    return tagged


# Copyright 2021, University of Kentucky


def d3tales_wf(paramset, identifier=None, smiles=None, wtune=True, solvent='acetonitrile',
               hf_mol_opt=False, wf_tag="", **kwargs):
    f10 = InitializeMolecule(identifier=identifier, smiles=smiles, **kwargs)

    mol_opt_params = paramset.hf_opt_groundState if hf_mol_opt else paramset.opt_groundState
    f26 = MolOpt(paramset=mol_opt_params, parents=f10, **kwargs)
    f30 = WTuning(paramset=paramset.wtuning, parents=f26, **kwargs)

    opt_parents = f30 if wtune else f10
    f31 = Optimization(paramset=paramset.opt_groundState, species="groundState", parents=opt_parents, **kwargs)
    f35 = Optimization(paramset=paramset.opt_anion1, species="anion1", parents=opt_parents, **kwargs)
    f36 = Optimization(paramset=paramset.opt_anion2, species="anion2", parents=opt_parents, **kwargs)
    f37 = Optimization(paramset=paramset.opt_cation1, species="cation1", parents=opt_parents, **kwargs)
    f38 = Optimization(paramset=paramset.opt_cation2, species="cation2", parents=opt_parents, **kwargs)

    f45 = Energy(paramset=paramset.energy_groundState, species="groundState", geometry="opt_anion1", parents=[f35],
                 **kwargs)
    f46 = Energy(paramset=paramset.energy_anion1, species="anion1", geometry="opt_groundState", parents=[f31], **kwargs)
    f47 = Energy(paramset=paramset.energy_groundState, species="groundState", geometry="opt_cation1", parents=[f37],
                 **kwargs)
    f48 = Energy(paramset=paramset.energy_cation1, species="cation1", geometry="opt_groundState", parents=[f31],
                 **kwargs)

    f51 = Energy(paramset=paramset.energy_groundState, parents=[f31], species='groundState', geometry="opt_groundState",
                 solvent=solvent, **kwargs)
    f55 = Energy(paramset=paramset.energy_anion1, parents=[f35], species='anion1', geometry="opt_anion1",
                 solvent=solvent, **kwargs)
    f56 = Energy(paramset=paramset.energy_anion2, parents=[f36], species='anion2', geometry="opt_anion2",
                 solvent=solvent, **kwargs)
    f57 = Energy(paramset=paramset.energy_cation1, parents=[f37], species='cation1', geometry="opt_cation1",
                 solvent=solvent, **kwargs)
    f58 = Energy(paramset=paramset.energy_cation2, parents=[f38], species='cation2', geometry="opt_cation2",
                 solvent=solvent, **kwargs)

    f61 = TDDFT(paramset=paramset.tddft_groundState, parents=[f31], **kwargs)
    f65 = TDDFT(paramset=paramset.tddft_anion1, species='anion1', parents=[f35], **kwargs)
    f66 = TDDFT(paramset=paramset.tddft_anion2, species='anion2', parents=[f36], **kwargs)
    f67 = TDDFT(paramset=paramset.tddft_cation1, species='cation1', parents=[f37], **kwargs)
    f68 = TDDFT(paramset=paramset.tddft_cation2, species='cation2', parents=[f38], **kwargs)

    # Establish fireworks in workflow
    fws = [f10, f31, f35, f36, f37, f38, f45, f46, f47, f48, f51, f55, f56, f57, f58, f61, f65, f66, f67, f68, ]
    if wtune:
        fws.extend([f26, f30])

    wf = Workflow(fws, name="{}gaus_{}".format(wf_tag, identifier or smiles))

    return wf



def omega_tune_wf(paramset, identifier=None, smiles=None, wtune=True, solvent='acetonitrile',
               hf_mol_opt=False, wf_tag="wt_", **kwargs):
    f10 = InitializeMolecule(identifier=identifier, smiles=smiles, **kwargs)

    f30 = WTuning(paramset=paramset.wtuning, parents=f10, **kwargs)

    # Establish fireworks in workflow
    fws = [f10, f30]

    wf = Workflow(fws, name="{}gaus_{}".format(wf_tag, identifier or smiles))

    return wf


def solv_energies_wf(paramset,
                     identifier=None, smiles=None, solvent='acetonitrile', wf_tag="solv_", **kwargs):
    f10 = InitializeMolecule(identifier=identifier, smiles=smiles, **kwargs)

    f51 = Energy(paramset=paramset.energy_groundState, parents=[f10], species='groundState', geometry="opt_groundState",
                 solvent=solvent, **kwargs)
    f55 = Energy(paramset=paramset.energy_anion1, parents=[f10], species='anion1', geometry="opt_anion1",
                 solvent=solvent, **kwargs)
    f56 = Energy(paramset=paramset.energy_anion2, parents=[f10], species='anion2', geometry="opt_anion2",
                 solvent=solvent, **kwargs)
    f57 = Energy(paramset=paramset.energy_cation1, parents=[f10], species='cation1', geometry="opt_cation1",
                 solvent=solvent, **kwargs)
    f58 = Energy(paramset=paramset.energy_cation2, parents=[f10], species='cation2', geometry="opt_cation2",
                 solvent=solvent, **kwargs)

    # Establish fireworks in workflow
    fws = [ f10, f51, f55, f56, f57, f58 ]

    wf = Workflow(fws, name="{}gaus_{}".format(wf_tag, identifier or smiles))

    return wf


def sams_wf(paramset, identifier=None, smiles=None, mol_opt_geom=None, wtune=True, wf_tag="", **kwargs):
    if wtune and mol_opt_geom is None and not kwargs.get("geom_from_smiles", False):
        raise ValueError(
            "sams_wf requires mol_opt_geom when wtune=True unless geom_from_smiles=True"
        )
    f10 = InitializeMolecule(identifier=identifier, smiles=smiles, mol_opt_geom=mol_opt_geom, **kwargs)
    f30 = WTuning(paramset=paramset.wtuning, parents=f10, **kwargs)

    opt_parents = f30 if wtune else f10
    f31 = Optimization(paramset=paramset.opt_groundState, species="groundState", parents=opt_parents, **kwargs)
    f35 = Optimization(paramset=paramset.opt_anion1, species="anion1", parents=opt_parents, **kwargs)
    f37 = Optimization(paramset=paramset.opt_cation1, species="cation1", parents=opt_parents, **kwargs)

    f45 = Energy(paramset=paramset.energy_groundState, species="groundState", geometry="opt_anion1", parents=[f35],
                 **kwargs)
    f46 = Energy(paramset=paramset.energy_anion1, species="anion1", geometry="opt_groundState", parents=[f31], **kwargs)
    f47 = Energy(paramset=paramset.energy_groundState, species="groundState", geometry="opt_cation1", parents=[f37],
                 **kwargs)
    f48 = Energy(paramset=paramset.energy_cation1, species="cation1", geometry="opt_groundState", parents=[f31],
                 **kwargs)

    f61 = TDDFT(paramset=paramset.tddft_groundState, parents=[f31], **kwargs)
    f65 = TDDFT(paramset=paramset.tddft_anion1, species='anion1', parents=[f35], **kwargs)
    f67 = TDDFT(paramset=paramset.tddft_cation1, species='cation1', parents=[f37], **kwargs)

    # Establish fireworks in workflow
    fws = [f10, f31, f35, f37, f45, f46, f47, f48, f61, f65, f67, ]
    if wtune:
        fws.extend([f30])

    wf = Workflow(fws, name="{}gaus_{}".format(wf_tag, identifier or smiles))

    return wf


def just_anion(paramset, identifier=None, smiles=None, wtune=False, solvent='acetonitrile',
               hf_mol_opt=False, **kwargs):
    f10 = InitializeMolecule(identifier=identifier, smiles=smiles, **kwargs)

    mol_opt_params = paramset.hf_opt_groundState if hf_mol_opt else paramset.opt_groundState
    f26 = MolOpt(paramset=mol_opt_params, parents=f10, **kwargs)
    f30 = WTuning(paramset=paramset.wtuning, parents=f26, **kwargs)

    opt_parents = f30 if wtune else f10

    f31 = Optimization(paramset=paramset.opt_groundState, species="groundState", parents=opt_parents, **kwargs)
    f35 = Optimization(paramset=paramset.opt_anion1, species="anion1", parents=opt_parents, **kwargs)
    f36 = Optimization(paramset=paramset.opt_anion2, species="anion2", parents=opt_parents, **kwargs)

    f45 = Energy(paramset=paramset.energy_groundState, species="groundState", geometry="opt_anion1", parents=[f35],
                 **kwargs)
    f46 = Energy(paramset=paramset.energy_anion1, species="anion1", geometry="opt_groundState", parents=[f31], **kwargs)

    f55 = Energy(paramset=paramset.energy_anion1, parents=[f35], species='anion1', geometry="opt_anion1",
                 solvent=solvent, **kwargs)
    f56 = Energy(paramset=paramset.energy_anion2, parents=[f36], species='anion2', geometry="opt_anion2",
                 solvent=solvent, **kwargs)

    f65 = TDDFT(paramset=paramset.tddft_anion1, species='anion1', parents=[f35], **kwargs)
    f66 = TDDFT(paramset=paramset.tddft_anion2, species='anion2', parents=[f36], **kwargs)

    # Establish fireworks in workflow
    fws = [f10, f31, f35, f36, f45, f46, f55, f56, f65, f66]

    if wtune:
        fws.extend([f26, f30])

    wf = Workflow(fws, name="anion_{}".format(identifier or smiles))

    return wf


def solv_wf(paramset, identifier=None, smiles=None, wtune=True, solvent='acetonitrile',
            hf_mol_opt=False, **kwargs):
    if not solvent:
        raise ValueError("solv_wf requires a solvent")
    f10 = InitializeMolecule(identifier=identifier, smiles=smiles,
                             **kwargs)

    mol_opt_params = paramset.hf_opt_groundState if hf_mol_opt else paramset.opt_groundState
    f26 = MolOpt(paramset=mol_opt_params, parents=f10, **kwargs)

    f30 = WTuning(paramset=paramset.wtuning, parents=f26, **kwargs)

    opt_parents = f30 if wtune else f10
    f31 = Optimization(paramset=paramset.opt_groundState, species="groundState", parents=opt_parents, solvent=solvent,
                       **kwargs)
    f37 = Optimization(paramset=paramset.opt_cation1, species="cation1", parents=opt_parents, solvent=solvent, **kwargs)
    f38 = Optimization(paramset=paramset.opt_cation2, species="cation2", parents=opt_parents, solvent=solvent, **kwargs)

    f47 = Energy(paramset=paramset.energy_groundState, species="groundState", geometry="solv_opt_cation1",
                 parents=[f37], solvent=solvent, **kwargs)
    f48 = Energy(paramset=paramset.energy_cation1, species="cation1", geometry="solv_opt_groundState", parents=[f31],
                 solvent=solvent, **kwargs)

    f61 = TDDFT(paramset=paramset.tddft_groundState, parents=[f31], solvent=solvent, solv_geom=True, **kwargs)
    f67 = TDDFT(paramset=paramset.tddft_cation1, species='cation1', parents=[f37], solvent=solvent, solv_geom=True,
                **kwargs)
    f68 = TDDFT(paramset=paramset.tddft_cation2, species='cation2', parents=[f38], solvent=solvent, solv_geom=True,
                **kwargs)

    # Establish fireworks in workflow
    fws = [f10, f31, f37, f38, f47, f48, f61, f67, f68, ]
    if wtune:
        fws.extend([f26, f30])

    wf = Workflow(fws, name="solv_{}".format(identifier or smiles))

    return wf


def hf_wf(paramset, identifier=None, smiles=None, hf_mol_opt=False, solvent=None, **kwargs):
    name_tag = kwargs.get("name_tag", "")
    f10 = InitializeMolecule(identifier=identifier, smiles=smiles, **_tagged_kwargs(kwargs))
    mol_opt_params = paramset.hf_opt_groundState if hf_mol_opt else paramset.opt_groundState
    f26 = MolOpt(paramset=mol_opt_params, parents=f10, **_tagged_kwargs(kwargs))
    f30 = WTuning(paramset=paramset.wtuning, parents=f26, **_tagged_kwargs(kwargs))

    f36 = Optimization(paramset=paramset.opt_groundState, species="groundState", parents=f30,
                       **_tagged_kwargs(kwargs))
    f37 = Optimization(paramset=paramset.hf_opt_groundState, species="groundState", parents=f30,
                       **_tagged_kwargs(kwargs, "hf_"))
    f46 = Optimization(paramset=paramset.opt_cation1, species="cation1", parents=f30, **_tagged_kwargs(kwargs))
    f47 = Optimization(paramset=paramset.hf_opt_cation1, species="cation1", parents=f30,
                       **_tagged_kwargs(kwargs, "hf_"))
    f56 = Optimization(paramset=paramset.opt_cation2, species="cation2", parents=f30, **_tagged_kwargs(kwargs))
    f57 = Optimization(paramset=paramset.hf_opt_cation2, species="cation2", parents=f30,
                       **_tagged_kwargs(kwargs, "hf_"))

    f38 = Energy(paramset=paramset.energy_groundState, species="groundState",
                 geometry="{}hf_opt_groundState".format(name_tag), parents=[f37],
                 **_tagged_kwargs(kwargs, "hfgeom_"))
    f39 = Energy(paramset=paramset.hfgeom_energy_groundState, species="groundState",
                 geometry="{}opt_groundState".format(name_tag), parents=[f36],
                 **_tagged_kwargs(kwargs, "hf_dftgeom_"))
    f48 = Energy(paramset=paramset.energy_cation1, species="cation1",
                 geometry="{}hf_opt_cation1".format(name_tag), parents=[f47],
                 **_tagged_kwargs(kwargs, "hfgeom_"))
    f49 = Energy(paramset=paramset.hfgeom_energy_cation1, species="cation1",
                 geometry="{}opt_cation1".format(name_tag), parents=[f46],
                 **_tagged_kwargs(kwargs, "hf_dftgeom_"))
    f58 = Energy(paramset=paramset.energy_cation2, species="cation2",
                 geometry="{}hf_opt_cation2".format(name_tag), parents=[f57],
                 **_tagged_kwargs(kwargs, "hfgeom_"))
    f59 = Energy(paramset=paramset.hfgeom_energy_cation2, species="cation2",
                 geometry="{}opt_cation2".format(name_tag), parents=[f56],
                 **_tagged_kwargs(kwargs, "hf_dftgeom_"))

    # Establish fireworks in workflow
    fws = [f10, f26, f30, f36, f37, f38, f39, f46, f47, f48, f49, f56, f57, f58, f59]
    wf = Workflow(fws, name="gaus_hf_{}".format(identifier or smiles))

    return wf


def huckaba_wf(paramset, identifier=None, smiles=None, solvent='DiMethylSulfoxide', wtune=True, hf_mol_opt=False,
               **kwargs):
    kwargs.update(dict(iop_str="0170700000"))
    # name = kwargs.get('mol_name')
    # species = "groundState" if "_p0" in name else "cation1" if "_p1" in name else "cation2"
    species = "groundState"

    f10 = InitializeMolecule(identifier=identifier, smiles=smiles, **kwargs)
    f26 = MolOpt(paramset=paramset.opt_groundState, parents=f10, **kwargs)
    f30 = WTuning(paramset=paramset.wtuning, parents=f26, **kwargs)
    f31 = Optimization(paramset=paramset.opt_groundState, species="groundState", parents=f30, **kwargs)

    opt_parents = f30 if wtune else f10

    f37 = Optimization(paramset=getattr(paramset, "opt_" + species), species=species, parents=opt_parents, solvent=solvent,
                       **kwargs)
    f63 = TDDFT(paramset=getattr(paramset, "tddft_" + species), parents=[f37], solvent=solvent,
                solv_geom=bool(solvent), **kwargs)

    fws = [f10, f37, f63]
    if wtune:
        fws.extend([f26, f30, f31])

    wf = Workflow(fws, name="special_{}".format(identifier or smiles))
    return wf


def just_nmr(paramset, identifier=None, smiles=None, solvent='acetonitrile', hf_mol_opt=False, **kwargs):
    name_tag = kwargs.get("name_tag", "")
    f10 = InitializeMolecule(identifier=identifier, smiles=smiles, **_tagged_kwargs(kwargs))
    f31 = Optimization(paramset=paramset.opt_groundState, species="groundState", parents=[f10], solvent=solvent,
                       **_tagged_kwargs(kwargs))
    geometry = "{}{}".format(name_tag, "solv_opt_groundState" if solvent else "opt_groundState")
    f76 = Energy(paramset=paramset.nmr_groundState, parents=[f31], species='groundState', geometry=geometry,
                 solvent=solvent, **_tagged_kwargs(kwargs, "nmr_"))

    # Establish fireworks in workflow
    fws = [f10, f31, f76]
    wf = Workflow(fws, name="gaus_nmr_{}".format(identifier or smiles))

    return wf


def just_tddft(paramset, identifier=None, smiles=None, wtune=False, solvent=None,
               hf_mol_opt=False, check_if_already_run=True, **kwargs):
    f10 = InitializeMolecule(identifier=identifier, smiles=smiles, **kwargs)

    mol_opt_params = paramset.hf_opt_groundState if hf_mol_opt else paramset.opt_groundState

    f26 = MolOpt(paramset=mol_opt_params, parents=f10, **kwargs)
    f30 = WTuning(paramset=paramset.wtuning, parents=f26, **kwargs)
    opt_parents = f30 if wtune else f10

    f31 = Optimization(paramset=paramset.opt_groundState, species="groundState", parents=opt_parents, solvent=solvent,
                       check_if_already_run=check_if_already_run, **kwargs)
    f37 = Optimization(paramset=paramset.opt_cation1, species="cation1", parents=opt_parents, solvent=solvent,
                       check_if_already_run=check_if_already_run, **kwargs)
    f38 = Optimization(paramset=paramset.opt_cation2, species="cation2", parents=opt_parents, solvent=solvent,
                       check_if_already_run=check_if_already_run, **kwargs)

    f61 = TDDFT(paramset=paramset.tddft_groundState, parents=[f31], solvent=solvent, solv_geom=bool(solvent), **kwargs)
    f67 = TDDFT(paramset=paramset.tddft_cation1, species='cation1', parents=[f37], solvent=solvent, solv_geom=bool(solvent),
                **kwargs)
    f68 = TDDFT(paramset=paramset.tddft_cation2, species='cation2', parents=[f38], solvent=solvent, solv_geom=bool(solvent),
                **kwargs)

    # Establish fireworks in workflow
    fws = [f10, f31, f37, f38, f61, f67, f68, ]
    if wtune:
        fws.extend([f26, f30])

    wf = Workflow(fws, name="tddft_{}".format(identifier or smiles))

    return wf


def just_initialize(paramset, identifier=None, smiles=None, solvent='acetonitrile', hf_mol_opt=False, **kwargs):
    f10 = InitializeMolecule(identifier=identifier, smiles=smiles, **kwargs)
    fws = [f10, ]
    wf = Workflow(fws, name="init_{}".format(identifier or smiles))
    return wf


# # RETIRED WORKFLOW. This class needs the OCELOT API to be installed.
# def dihed_rot(paramset, identifier=None, smiles=None, solvent='acetonitrile', hf_mol_opt=False, **kwargs):
#     f10 = InitializeMolecule(identifier=identifier, smiles=smiles, **kwargs)
#     f12 = LowestEConformer(smiles=smiles, paramset=paramset.semi_empirical, parents=f10, **kwargs)
#     f26 = Optimization(paramset=paramset.opt_groundState, geometry="conformer", species='groundState', parents=f12,
#                        **kwargs)
#     f30 = WTuning(paramset=paramset.wtuning, parents=f26, **kwargs)
#     f36 = Optimization(paramset=paramset.opt_groundState, species="groundState", parents=f30, **kwargs)
#
#     # fws = [f10, f36, ]  # exclude omega tuning
#     fws = [f10, f12, f26, f30, f36, ]  # include omega tuning
#
#     for degree in np.linspace(start=0, stop=180, num=19):
#         fw = DihedRot(paramset=paramset.opt_groundState, dihed_degree=degree, parents=f36, **kwargs)
#         fws.append(fw)
#
#     wf = Workflow(fws, name="dihedrot_{}".format(identifier or smiles))
#     return wf


def specialized_job(paramset, identifier=None, smiles=None, solvent='acetonitrile', wtune=True, hf_mol_opt=False,
                    check_if_already_run=False, **kwargs):
    kwargs.update(dict(iop_str="0170700000"))
    # name = kwargs.get('mol_name')
    # species = "groundState" if "_p0" in name else "cation1" if "_p1" in name else "cation2"
    species = "groundState"

    f10 = InitializeMolecule(identifier=identifier, smiles=smiles, **kwargs)
    f26 = MolOpt(paramset=paramset.opt_groundState, parents=f10, **kwargs)
    f30 = WTuning(paramset=paramset.wtuning, parents=f26, **kwargs)

    opt_parents = f30 if wtune else f10

    f36 = Optimization(paramset=getattr(paramset, "opt_" + species), species=species, parents=opt_parents, **kwargs)
    f37 = Optimization(paramset=getattr(paramset, "opt_" + species), species=species, parents=opt_parents, solvent=solvent,
                       **kwargs)
    f63 = TDDFT(paramset=getattr(paramset, "tddft_" + species), parents=[f36], **kwargs)

    fws = [f10, f36, f37, f63]
    if wtune:
        fws.extend([f26, f30])

    wf = Workflow(fws, name="special_{}".format(identifier or smiles))
    return wf


def molDisc_wf(paramset, identifier=None, smiles=None, wtune=True,
               wf_tag="", **kwargs):
    f10 = InitializeMolecule(identifier=identifier, smiles=smiles, **kwargs)

    f26 = MolOpt(paramset=paramset.opt_groundState, parents=f10, **kwargs)
    f30 = WTuning(paramset=paramset.wtuning, parents=f26, **kwargs)

    opt_parents = f30 if wtune else f10
    f31 = Optimization(paramset=paramset.opt_groundState, species="groundState", parents=opt_parents, **kwargs)
    f35 = Optimization(paramset=paramset.opt_anion1, species="anion1", parents=opt_parents, **kwargs)
    f37 = Optimization(paramset=paramset.opt_cation1, species="cation1", parents=opt_parents, **kwargs)

    f45 = Energy(paramset=paramset.energy_groundState, species="groundState", geometry="opt_anion1", parents=[f35],
                 **kwargs)
    f46 = Energy(paramset=paramset.energy_anion1, species="anion1", geometry="opt_groundState", parents=[f31], **kwargs)
    f47 = Energy(paramset=paramset.energy_groundState, species="groundState", geometry="opt_cation1", parents=[f37],
                 **kwargs)
    f48 = Energy(paramset=paramset.energy_cation1, species="cation1", geometry="opt_groundState", parents=[f31],
                 **kwargs)

    # Establish fireworks in workflow
    fws = [f10, f31, f35, f37, f45, f46, f47, f48]
    if wtune:
        fws.extend([f26, f30])

    wf = Workflow(fws, name="{}gaus_{}".format(wf_tag, identifier or smiles))

    return wf
