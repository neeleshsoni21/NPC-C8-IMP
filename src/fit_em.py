"""Fit an IMP/PMI nuclear pore complex (NPC) model to EM density.

This script:
- builds NR/IR/CR ring molecules for the NPC from sequences and PDB files,
- arranges them into 8 symmetric spokes,
- sets up rigid bodies, symmetry constraints, excluded volume, and EM restraints,
- and finally runs replica-exchange Monte Carlo sampling.

Inputs such as PDBs, FASTA and Gaussian mixture models (GMMs) are configured
via the --data_dir command-line argument.
"""

import IMP
import IMP.atom
import IMP.core
import IMP.bayesianem
import IMP.bayesianem.restraint
import IMP.rmf
import IMP.pmi
import IMP.pmi.dof
import IMP.pmi.restraints.stereochemistry
import IMP.pmi.topology
import IMP.pmi.tools
import IMP.pmi.output
import IMP.pmi.macros
import IMP.pmi.io.crosslink
import IMP.pmi.restraints
import IMP.pmi.restraints.em
import IMP.pmi.restraints.stereochemistry
import IMP.pmi.restraints.crosslinking
import IMP.pmi.restraints.npc
import IMP.pmi.restraints.basic
from IMP.pmi.io.crosslink import FilterOperator as FO

import numpy as np
import os
import time
from argparse import ArgumentParser, RawDescriptionHelpFormatter

import matplotlib.pyplot as plt
import matplotlib.cm as cm
import matplotlib as mplt

import operator
from collections import defaultdict, OrderedDict
import sys
import json
import math
import traceback

def parse_arguments():
	"""Parse command-line arguments and normalize input/output paths.

	Returns
	-------
	argparse.Namespace
		Object with `data_dir` and `output_dir` converted to absolute paths.
	"""
	parser = ArgumentParser(formatter_class=RawDescriptionHelpFormatter)
	parser.add_argument("-o", "--output_dir", default="output", help="Output files directory")
	parser.add_argument("-d", "--data_dir", default="data", help="Data files directory")

	args = parser.parse_args()
	args.data_dir = os.path.abspath(args.data_dir)
	args.output_dir = os.path.abspath(args.output_dir)

	return args

def get_input_chains(fname_json):
	"""Load PDB-to-model chain mapping and rigid-body labels from JSON.

	The JSON file maps a short PDB chain identifier (e.g. "h_br") to a
	model chain id, molecule name and rigid-body name. This is turned into
	an OrderedDict keyed by (molecule_name, pdb_chain_key).
	"""

	molchains=OrderedDict()

	with open(fname_json, "r") as json_file:
		data = json.load(json_file)

	
	for pdbchn, (mdlchn, molname, rb_name) in data.items():
		molchains[(molname,pdbchn)] = [mdlchn,rb_name]

	return molchains

def create_molecule_representation(st, molchains, nrircr_seqs, nr_pdb_fn, ir_pdb_fn, cr_pdb_fn, beadsize_0, out_path, rcolors, subunits=1):
	"""Create PMI molecule objects for NR/IR/CR rings and clone them into spokes.

	Parameters
	----------
	st : IMP.pmi.topology.State
		PMI state used to create molecules.
	molchains : OrderedDict
		Mapping from (molecule_name, pdb_chain_key) to (model_chain_id, rb_name).
	nrircr_seqs : IMP.pmi.topology.Sequences
		Sequences for all NR/IR/CR proteins.
	nr_pdb_fn, ir_pdb_fn, cr_pdb_fn : str
		Paths to aligned NR/IR/CR PDB files.
	beadsize_0 : int
		Resolution (in residues) for the coarse-grained representation.
	out_path : str
		Directory where per-molecule GMMs will be written.
	rcolors : iterator
		Iterator yielding RGB triplets for coloring each molecule.
	subunits : int
		Number of NPC spokes (usually 8).

	Returns
	-------
	clone_mols : OrderedDict
		Maps each original molecule to its clones in all spokes.
	RB_Dict : OrderedDict
		Maps rigid-body name to the list of molecules belonging to that RB.
	"""

	all_mols =[]; all_mols_names =OrderedDict() 
	RB_Dict = OrderedDict()

	for (molname,pdbchn),(mdlchn,rb_name) in molchains.items():

		print(molname,pdbchn,mdlchn,rb_name)

		npc_ring = pdbchn.split('_')[1]
		ring_chain = pdbchn.split('_')[0]

		pdb_fn = None
		if npc_ring=='br':
			pdb_fn = None
		elif npc_ring=='nr':
			pdb_fn = nr_pdb_fn
		elif npc_ring=='ir':
			pdb_fn = ir_pdb_fn
		elif npc_ring=='cr':
			pdb_fn = cr_pdb_fn

		if npc_ring=='br':
			continue

		if rb_name not in RB_Dict.keys():
			RB_Dict[rb_name]=[]


		if molname not in all_mols_names.keys():
			nup_mol = st.create_molecule(molname, sequence=nrircr_seqs[molname], chain_id=mdlchn)
			all_mols_names[molname]=[nup_mol]
		else:
			nup_mol_org = all_mols_names[molname][0]
			nup_mol = nup_mol_org.create_copy(chain_id=mdlchn)
			all_mols_names[molname].append(nup_mol)

		nup_atomic0 = nup_mol.add_structure(pdb_fn, chain_id=ring_chain, offset=0, ca_only = True)
		
		rcolor = next(rcolors);
		print("Color:",rcolor)

		local_mol_num_index = len(all_mols_names[molname])-1
		nup_mol.add_representation(
				nup_mol.get_atomic_residues(),
				resolutions=[beadsize_0], color=rcolor,
				density_residues_per_component=10,
				density_prefix=out_path+'/'+molname+'_'+str(local_mol_num_index)+'_gmm',
				density_force_compute=True,
				density_voxel_size=10.0
				)
		all_mols.append(nup_mol)
		RB_Dict[rb_name].append(nup_mol)

	clone_mols=OrderedDict()
	
	for mol in all_mols:
		mol_hier = mol.get_hierarchy()
		mol_chain_id = IMP.atom.get_chain_id(mol_hier)
		clone_mols[mol]=[mol]

	for nc in range(1,subunits):

		for mol in all_mols:
			mol_hier = mol.get_hierarchy()
			mol_chain_id = IMP.atom.get_chain_id(mol_hier)

			#newchain = mol_chain_id[0]+str(nc+1)
			newchain = mol_chain_id+str(nc)
			clone = mol.create_clone(newchain)
			clone_mols[mol].append(clone)

			print("Subunit:",nc, "Chain Added:",newchain)

	return clone_mols, RB_Dict


def setup_mols_rigid_bodies(dof, clone_mols, RB_Dict, num_spokes):
	"""Create rigid bodies for each NPC spoke and rigid-body group.

	Each rigid-body label in `RB_Dict` is instantiated once per spoke
	using the residues of the cloned molecules.
	"""

	for rb_name, rb_set in RB_Dict.items():
		for nc in range(0,num_spokes):
			Residue_Set_i = []

			for mol0 in rb_set:
				moli = clone_mols[mol0][nc]
				Residue_Set_i+= list(moli.get_residues())

			dof.create_rigid_body(
				rigid_parts=Residue_Set_i,
				max_trans=MC_TRANS,
				max_rot=MC_ROT)

	return dof

def setup_symmetry_constrain(dof, clone_mols, RB_Dict, num_spokes):
	"""Constrain all spokes to be related by 8-fold rotational symmetry.

	Symmetry is enforced by constraining the residues of each rigid body
	in spoke 0 to the corresponding residues in spokes 1..num_spokes-1
	via rotations around the Z axis.
	"""

	# --------------------------------------------------------------
	# Setup Symmetry Constraint
	# --------------------------------------------------------------

	center = IMP.algebra.Vector3D([0, 0, 0])

	#All residue sin the rigid body should be costrain together
	for rb_name, rb_set in RB_Dict.items():
		
		Residue_Set_0 = []; 
		for mol0 in rb_set:
			Residue_Set_0+= list(mol0.get_residues())

		for nc in range(1,num_spokes):

			Residue_Set_i = []

			for mol0 in rb_set:
				moli = clone_mols[mol0][nc]
				Residue_Set_i+= list(moli.get_residues())
			
			
			rot = IMP.algebra.get_rotation_about_axis([0, 0, 1], 2*math.pi*(nc)/8)
			transform = IMP.algebra.get_rotation_about_point(center, rot)
			
			dof.constrain_symmetry(
				Residue_Set_0,
				Residue_Set_i,
				transform,resolution=IMP.atom.ALL_RESOLUTIONS)

	return dof

def setup_em_restraint(hier, gmmfilename, EM_SLOPE, EMR_WEIGHT):
	"""Create and add a Gaussian EM restraint against the target density.

	Parameters
	----------
	hier : IMP.atom.Hierarchy
		Root hierarchy of the system.
	gmmfilename : str
		Path to the target GMM file (Gaussian mixture representation of the EM map).
	EM_SLOPE : float
		Slope parameter for the Gaussian EM restraint.
	EMR_WEIGHT : float
		Weight of the EM restraint in the total scoring function.
	"""

	densities = IMP.atom.Selection(hier, representation_type=IMP.atom.DENSITIES).get_selected_particles()

	gem = IMP.bayesianem.restraint.GaussianEMRestraintWrapper(
		densities, gmmfilename, 
		scale_target_to_mass=True, slope=EM_SLOPE)

	gem.set_label("EM")
	gem.add_to_model()
	gem.set_weight(EMR_WEIGHT)
	t0 = gem.evaluate()
	print('Eval. EM at t0: ', t0)
	return gem

def setup_NPC_specific_excluded_volume_restraint(hier, num_spokes, clone_mols, output_objects, EV_RESOLUTION):
	"""Set up excluded-volume restraints within and between NPC spokes.

	This function enforces:
	- excluded volume between rigid bodies within a reference spoke, and
	- excluded volume between corresponding molecules in spoke 0 and all
	  other spokes, to avoid clashes when imposing symmetry.
	"""
	# --------------------------------------------------------------
	#  EXCLUDED VOLUME RESTRAINTS
	# --------------------------------------------------------------

	#GET RigidBodies in a single SPOKES
	SPOKE_0_MOLS_RBS=[]
	for rb_name, rb_set in RB_Dict.items():
		temp_list = []
		for mol0 in rb_set:
			temp_list.append(mol0)
		SPOKE_0_MOLS_RBS.append(temp_list)

	#APPLY INTER-RIGID Body from Single Spoke
	for rbi in range(0,len(SPOKE_0_MOLS_RBS)):
		for rbj in range(0,len(SPOKE_0_MOLS_RBS)):
			if rbi>=rbj:
				continue

			#Excluded volume for main spoke
			evr0 = IMP.pmi.restraints.stereochemistry.ExcludedVolumeSphere(
				included_objects=SPOKE_0_MOLS_RBS[rbi],
				other_objects=SPOKE_0_MOLS_RBS[rbj],
				resolution=EV_RESOLUTION,
				label='Intra_Spoke_0')
			evr0.add_to_model()
			output_objects.append(evr0)

	#SINCE NPC HERE IS RINGS, ASSUMING NR-NR and IR-IR Interactions for excluded volume
	SPOKE_0_MOLS=[]
	for rb_name, rb_set in RB_Dict.items():
		for mol0 in rb_set:
			SPOKE_0_MOLS.append(mol0)

	#CONSIDER ONLY NEIGHBORING SPOKES
	for nc in [1,num_spokes-1]:
		SPOKE_nc_MOLS=[];
		for rb_name, rb_set in RB_Dict.items():
			for mol0 in rb_set:
				moli = clone_mols[mol0][nc]
				SPOKE_nc_MOLS.append(moli)

		#Excluded volume for main spoke
		evri = IMP.pmi.restraints.stereochemistry.ExcludedVolumeSphere(
			included_objects=SPOKE_0_MOLS,
			other_objects=SPOKE_nc_MOLS,
			resolution=EV_RESOLUTION,
			label='Inter_Spoke_0'+str(nc))
		evri.add_to_model()
		output_objects.append(evri)

	return output_objects

def shuffle_configuration(NPC_MOLS_To_Shuffle, gmm_com, BBox_Size=500, INIT_TRANS=500):
	"""Randomize initial positions of molecules inside a bounding box.

	NPC molecules are shuffled inside a box centered on the EM GMM
	center-of-mass before sampling, to avoid getting stuck in poor
	initial configurations.
	"""	
	BBx1,BBy1,BBz1 = gmm_com[0]-BBox_Size/2, gmm_com[1]-BBox_Size/2, gmm_com[2]-BBox_Size/2
	BBx2,BBy2,BBz2 = gmm_com[0]+BBox_Size/2, gmm_com[1]+BBox_Size/2, gmm_com[2]+BBox_Size/2

	IMP.pmi.tools.shuffle_configuration(NPC_MOLS_To_Shuffle, 
		bounding_box=((BBx1,BBy1,BBz1),(BBx2,BBy2,BBz2)), 
		max_translation=INIT_TRANS)

def run_sampling(mdl, hier, dof, output_objects, out_path, MC_STEPS_PER_FRAME, NUM_FRAMES, MIN_REX_TEMP, MAX_REX_TEMP):
	"""Run replica-exchange Monte Carlo sampling of the NPC model.

	The sampling macro writes trajectories and best-scoring models into
	`out_path` and returns the ReplicaExchange macro instance.
	"""
	rex = IMP.pmi.macros.ReplicaExchange(
		mdl,
		root_hier=hier,
		monte_carlo_sample_objects=dof.get_movers(),
		global_output_directory=f'{out_path}/REX/',
		output_objects=output_objects,
		monte_carlo_steps=MC_STEPS_PER_FRAME,
		number_of_best_scoring_models=1,
		number_of_frames=NUM_FRAMES,
		score_moved=True,
		mmcif = True,
		#atomistic = True,
		replica_exchange_minimum_temperature=MIN_REX_TEMP,
		replica_exchange_maximum_temperature=MAX_REX_TEMP
	)
	rex.execute_macro()

	return rex


# Main script logic
if __name__ == '__main__':

	# Parse user-provided options (data and output directories)
	args = parse_arguments()

	# Create the IMP model and PMI System/State containers
	mdl = IMP.Model()
	s = IMP.pmi.topology.System(mdl)
	st = s.create_state()

	MC_TRANS = 1.0; MC_ROT   = 1 * (22/7) / 180
	# Above Monte Carlo step sizes are used when defining rigid-body movers.

	# Colors
	# Pre-generate a long list of RGB colors and iterate over them so that
	# each molecule gets a distinct, visually distinguishable color.
	Rcolor1 = plt.get_cmap('Set3', 12)
	Rcolor2 = plt.get_cmap('Pastel1', 8)
	Rcolor3 = plt.get_cmap('tab20', 20)
	Rcolor4 = plt.get_cmap('tab20c', 20)
	Rcolor5 = plt.get_cmap('tab20b', 20)
	Rcolors = iter(np.vstack((
		Rcolor1(np.linspace(0,1,12))[:,0:3],
		Rcolor2(np.linspace(0,1,8))[:,0:3],
		Rcolor3(np.linspace(0,1,20))[:,0:3],
		Rcolor4(np.linspace(0,1,20))[:,0:3],
		Rcolor5(np.linspace(0,1,20))[:,0:3]
		)))
	
	# FASTA file with sequences for all NR/IR/CR NPC proteins.
	nrircr_fastafile = os.path.join(args.data_dir,'fasta/NR_IR_CR.fasta')

	# Create molecules
	nr_pdb_fn=os.path.join(args.data_dir,'pdbs/NR_aligned_v2.pdb')
	ir_pdb_fn=os.path.join(args.data_dir,'pdbs/IR_aligned_v2.pdb')
	cr_pdb_fn=os.path.join(args.data_dir,'pdbs/CR_aligned_v2.pdb')
	

	molchains = get_input_chains('./data/protein_chains_NRIRCR_RBDefs.json')
	# Mapping of PDB chain keys to model chains and rigid-body identifiers.

	num_spokes = 8
	beadsize_0 = 1
	EV_RESOLUTION = beadsize_0

	nrircr_seqs = IMP.pmi.topology.Sequences(nrircr_fastafile)
	clone_mols = []
	# Build molecules, add atomic and coarse-grained representations and clone
	# them into `clone_mols` spokes; also prepare the rigid-body grouping.
	clone_mols, RB_Dict = create_molecule_representation(st, 
		molchains, nrircr_seqs, nr_pdb_fn, ir_pdb_fn, cr_pdb_fn, 
		beadsize_0=beadsize_0, out_path=args.output_dir, rcolors=Rcolors,
		subunits=num_spokes)


	hier = s.build()
	# Convert the topology specification (System/State/Molecules) into a
	# concrete IMP hierarchy.

	dof = IMP.pmi.dof.DegreesOfFreedom(mdl)

	out = IMP.pmi.output.Output()
	out.init_rmf(args.output_dir+"/post_shuffle.rmf3", hierarchies=[hier])
	out.write_rmf(args.output_dir+"/post_shuffle.rmf3")
	out.close_rmf(args.output_dir+"/post_shuffle.rmf3")

	dof = setup_mols_rigid_bodies(dof, clone_mols, RB_Dict, num_spokes)
	# Attach rigid-body movers for all spokes and rigid-body groups.

	dof =setup_symmetry_constrain(dof, clone_mols, RB_Dict, num_spokes)
	
	mdl.update()

	output_objects=[]

	gmmfilename =  f'{args.data_dir}/gmms/CRIRNRBR_Transformed_C8.txt'
	# Target GMM file describing the EM density of the full NPC.

	gem = setup_em_restraint(hier, gmmfilename, EM_SLOPE=0.2, EMR_WEIGHT=1.0)
	output_objects.append(gem)
	gmm_com = gem.get_center_of_mass()

	output_objects = setup_NPC_specific_excluded_volume_restraint(hier, num_spokes, clone_mols, output_objects, EV_RESOLUTION)

	# Finally, run the replica-exchange Monte Carlo sampling.
	run_sampling(mdl, hier, dof, output_objects, args.output_dir,
				 MC_STEPS_PER_FRAME=20, NUM_FRAMES=5000,
				 MIN_REX_TEMP=1.0, MAX_REX_TEMP=4.0)


