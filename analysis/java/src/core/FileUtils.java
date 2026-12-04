package core;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

public class FileUtils {

    private static final Pattern DUMP_NAME = Pattern.compile("dump\\.(\\d+)\\.txt");

    /**
     * Parses a single LAMMPS dump file into a list of polymer chains.
     *
     * Column positions are read from the "ITEM: ATOMS ..." header, so both
     * "id type x y z xu yu zu" and "id mol type x y z xu yu zu" dumps work.
     * Unwrapped coordinates (xu yu zu) are used; atoms are sorted by id and
     * grouped into consecutive chains of {@code nn} monomers.
     */
    public static List<Polymer> readDumpFile(String filePath, int nn) throws IOException {
        List<Monomer> monomers = new ArrayList<>();
        try (BufferedReader reader = new BufferedReader(new FileReader(filePath))) {
            String line;
            int atomCount = 0;
            // Find the number of atoms
            while ((line = reader.readLine()) != null && !line.contains("ITEM: NUMBER OF ATOMS")) {}
            if ((line = reader.readLine()) != null) {
                atomCount = Integer.parseInt(line.trim());
            }
            // Find the start of the atom data and read the column layout from its header
            while ((line = reader.readLine()) != null && !line.contains("ITEM: ATOMS")) {}
            if (line == null) {
                throw new IOException("No 'ITEM: ATOMS' section in " + filePath);
            }
            String header = line.trim().substring("ITEM: ATOMS".length()).trim();
            List<String> columns = Arrays.asList(header.split("\\s+"));
            int idCol = columns.indexOf("id");
            int typeCol = columns.indexOf("type");
            int xCol = columns.indexOf("xu");
            int yCol = columns.indexOf("yu");
            int zCol = columns.indexOf("zu");
            if (idCol < 0 || typeCol < 0 || xCol < 0 || yCol < 0 || zCol < 0) {
                throw new IOException("Dump " + filePath + " needs id, type, xu, yu, zu columns; found " + columns);
            }
            int minParts = Math.max(Math.max(idCol, typeCol), Math.max(xCol, Math.max(yCol, zCol))) + 1;

            for (int i = 0; i < atomCount; i++) {
                line = reader.readLine();
                if (line == null || line.trim().isEmpty()) continue;
                String[] parts = line.trim().split("\\s+");
                if (parts.length < minParts) continue;

                int id = Integer.parseInt(parts[idCol]);
                int type = Integer.parseInt(parts[typeCol]);
                double x = Double.parseDouble(parts[xCol]);
                double y = Double.parseDouble(parts[yCol]);
                double z = Double.parseDouble(parts[zCol]);
                monomers.add(new Monomer(new Vector(x, y, z), Vector.ZERO, Vector.ZERO, 1.0, type, id));
            }
        }

        monomers.sort((m1, m2) -> Integer.compare(m1.getIdx(), m2.getIdx()));
        List<Polymer> polymers = new ArrayList<>();
        if (nn > 0 && !monomers.isEmpty()) {
            int nChains = monomers.size() / nn;
            for (int i = 0; i < nChains; i++) {
                Polymer polymer = new Polymer(i + 1);
                for (int j = 0; j < nn; j++) {
                    polymer.addMonomer(monomers.get(i * nn + j));
                }
                polymers.add(polymer);
            }
        }
        return polymers;
    }

    /**
     * Extracts the LAMMPS timestep from a dump file name such as
     * ".../coord/dump.005000000.txt". Only the file name is inspected, so
     * digits elsewhere in the path (e.g. "langevin-1.1/") do not interfere.
     */
    public static int timestepFromPath(String filePath) {
        Matcher m = DUMP_NAME.matcher(new File(filePath).getName());
        if (!m.matches()) {
            throw new IllegalArgumentException("Not a dump.<step>.txt file: " + filePath);
        }
        return Integer.parseInt(m.group(1));
    }
}
