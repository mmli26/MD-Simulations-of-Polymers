import numpy as np
import time

def generate_polymer_data():
    NN = 1      # Degree of polymerization
    mm = 12696  # Number of polymer chains
    rho = 0.005 # Density

    n_atoms = NN * mm
    n_bonds = mm * (NN - 1) if NN > 1 else 0
    n_angles = mm * (NN - 2) if NN > 2 else 0
    
    box_side_length = (n_atoms / rho)**(1.0/3.0)
    pbcl = box_side_length / 2.0

    # Array to store [mol_id, type, x, y, z] for each atom
    atoms = np.zeros((n_atoms, 5)) 

    atom_id_counter = 0
    print("Generating polymer chains...")
    start_time = time.time()

    for i in range(mm):
        mol_id = i + 1
        
        first_monomer_pos = (np.random.rand(3) * 2 - 1) * (pbcl - 1.0)
        
        atom_type = 2 if NN == 1 else 2 # End monomer (type 2)
        atoms[atom_id_counter] = [mol_id, atom_type, *first_monomer_pos]
        atom_id_counter += 1

        last_pos = first_monomer_pos

        for j in range(1, NN):
            while True:
                p = np.random.randn(3)
                p /= np.linalg.norm(p)
                
                new_pos = last_pos + p
                
                if np.all(np.abs(new_pos) < pbcl):
                    break
            
            # Assign atom type: 2 for ends, 1 for inside
            atom_type = 2 if j == NN - 1 else 1
            atoms[atom_id_counter] = [mol_id, atom_type, *new_pos]
            last_pos = new_pos
            atom_id_counter += 1

        if (i + 1) % 1000 == 0:
            print(f"  ...generated {i + 1}/{mm} chains")

    end_time = time.time()
    print(f"Chain generation finished in {end_time - start_time:.2f} seconds.\n")

    print("Writing LAMMPS data file: polymer.dat")
    with open("polymer.dat", "w") as f:
        f.write("LAMMPS Description\n\n")
        f.write(f"{n_atoms} atoms\n")
        if n_bonds > 0: f.write(f"{n_bonds} bonds\n")
        if n_angles > 0: f.write(f"{n_angles} angles\n")
        f.write("\n")

        f.write("2 atom types\n")
        if n_bonds > 0: f.write("1 bond types\n")
        if n_angles > 0: f.write("1 angle types\n")
        f.write("\n")

        f.write(f"{-pbcl:.6f} {pbcl:.6f} xlo xhi\n")
        f.write(f"{-pbcl:.6f} {pbcl:.6f} ylo yhi\n")
        f.write(f"{-pbcl:.6f} {pbcl:.6f} zlo zhi\n")
        f.write("\n")

        f.write("Masses\n\n")
        f.write("1 1.00\n")
        f.write("2 1.00\n\n")

        f.write("Atoms\n\n")
        for k in range(n_atoms):
            atom_id = k + 1
            mol_id, type_id, x, y, z = atoms[k]
            f.write(f"{atom_id} {int(mol_id)} {int(type_id)} 0.0 {x:.6f} {y:.6f} {z:.6f}\n")
            
        if n_bonds > 0:
            f.write("\nBonds\n\n")
            bond_id = 0
            for i in range(mm):
                for j in range(NN - 1):
                    bond_id += 1
                    atom1 = i * NN + j + 1
                    atom2 = i * NN + j + 2
                    f.write(f"{bond_id} 1 {atom1} {atom2}\n")

        if n_angles > 0:
            f.write("\nAngles\n\n")
            angle_id = 0
            for i in range(mm):
                for j in range(NN - 2):
                    angle_id += 1
                    atom1 = i * NN + j + 1
                    atom2 = i * NN + j + 2
                    atom3 = i * NN + j + 3
                    f.write(f"{angle_id} 1 {atom1} {atom2} {atom3}\n")
    
    print("File 'polymer.dat' created successfully.")


if __name__ == "__main__":
    generate_polymer_data()
