import analysis.*;
import core.FileUtils;
import core.Polymer;
import java.io.File;
import java.io.FileWriter;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.Scanner;
import java.util.TreeMap;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

public class Main {

    public static void main(String[] args) {
        Scanner scanner = new Scanner(System.in);
        Map<String, String> params = new TreeMap<>();
        System.out.println("Enter parameters, one per line (NN, directory, initStep, endStep, analysis), then RUN.");
        System.out.println("Analyses: RG2COM, R2S, BIBK, MSD, POQ, QTENSOR. Example: java -cp out Main < params.example");

        while (true) {
            String line = scanner.nextLine();
            if (line.equalsIgnoreCase("RUN")) break;
            String[] parts = line.split("\\s+", 2);
            if (parts.length >= 2) params.put(parts[0], parts[1]);
        }

        String directoryPath = params.getOrDefault("directory", "./");
        int nn = Integer.parseInt(params.getOrDefault("NN", "0"));
        int initStep = Integer.parseInt(params.getOrDefault("initStep", "0"));
        int endStep = Integer.parseInt(params.getOrDefault("endStep", "0"));
        String analysisType = params.getOrDefault("analysis", "").toUpperCase();

        System.out.println("Scanning for trajectory files in: " + directoryPath);
        List<String> filePaths = findTrajectoryFiles(directoryPath, initStep, endStep);
        if (filePaths.isEmpty()) {
            System.err.println("No trajectory files found. Exiting.");
            return;
        }
        System.out.println("Found " + filePaths.size() + " files to analyze.");
        runAnalysis(analysisType, filePaths, nn);
        System.out.println("Analysis complete.");
    }

    public static List<String> findTrajectoryFiles(String directoryPath, int initStep, int endStep) {
        List<String> filePaths = new ArrayList<>();
        File directory = new File(directoryPath);
        File[] files = directory.listFiles();
        if (files == null) {
            System.err.println("Error: Cannot list files in directory: " + directoryPath);
            return filePaths;
        }

        Pattern pattern = Pattern.compile("dump\\.(\\d{9})\\.txt");
        for (File file : files) {
            Matcher matcher = pattern.matcher(file.getName());
            if (matcher.matches()) {
                int step = Integer.parseInt(matcher.group(1));
                if (step >= initStep && step <= endStep) {
                    filePaths.add(file.getAbsolutePath());
                }
            }
        }
        Collections.sort(filePaths);
        return filePaths;
    }

    public static void runAnalysis(String analysisType, List<String> filePaths, int nn) {
        String outputFileName = analysisType.toLowerCase() + ".txt";
        try (FileWriter writer = new FileWriter(outputFileName)) {
            switch (analysisType) {
                case "MSD":
                    MSD_MON msd = new MSD_MON();
                    Map<Integer, Double> resultMsd = msd.calcMsd(filePaths, nn);
                    for (Map.Entry<Integer, Double> entry : resultMsd.entrySet()) {
                        writer.write(entry.getKey() + " " + entry.getValue() + "\n");
                    }
                    break;
                case "POQ":
                    POQ poq = new POQ();
                    List<Double> qValues = new ArrayList<>();
                    for (int i = 0; i < 65; i++) qValues.add(0.01 * Math.exp((double)i / 10.0));
                    Map<Double, Double> resultPoq = poq.calcPOQ(filePaths, qValues, nn);
                    for (Map.Entry<Double, Double> entry : resultPoq.entrySet()) {
                        writer.write(entry.getKey() + " " + entry.getValue() + "\n");
                    }
                    break;
                case "QTENSOR":
                    qTensor qtensor = new qTensor();
                    double nematicOrder = qtensor.calcQTensor(filePaths, nn);
                    writer.write("# Nematic Order Parameter (S): " + nematicOrder + "\n");
                    break;
                default:
                    System.out.println("Loading data for " + analysisType + "...");
                    List<Polymer> trajectory = loadTrajectoryFromPaths(filePaths, nn);
                    System.out.println("Data loaded.");
                    if(analysisType.equals("RG2COM")) {
                        RG2com rg2com = new RG2com();
                        double resultRg2 = rg2com.calcRG2com(trajectory);
                        writer.write("#<Rg^2> " + resultRg2 + "\n");
                    } else if(analysisType.equals("R2S")) {
                         R2S r2s = new R2S();
                        Map<Integer, Double> resultR2S = r2s.calcR2S(trajectory);
                        for (Map.Entry<Integer, Double> entry : resultR2S.entrySet()) {
                            writer.write(entry.getKey() + " " + entry.getValue() + "\n");
                        }
                    } else if(analysisType.equals("BIBK")) {
                        BIBK bibk = new BIBK();
                        Map<Integer, Double> resultBibk = bibk.calcBIBK(trajectory);
                        for (Map.Entry<Integer, Double> entry : resultBibk.entrySet()) {
                            writer.write(entry.getKey() + " " + entry.getValue() + "\n");
                        }
                    } else {
                        System.err.println("Unknown analysis type  + analysisType + . Use RG2COM, R2S, BIBK, MSD, POQ or QTENSOR.");
                    }
            }
        } catch (IOException e) {
            e.printStackTrace();
        }
    }

    public static List<Polymer> loadTrajectoryFromPaths(List<String> filePaths, int nn) {
        List<Polymer> trajectory = new ArrayList<>();
        for (String path : filePaths) {
            try {
                trajectory.addAll(FileUtils.readDumpFile(path, nn)); // Use FileUtils here
            } catch (IOException e) {
                System.err.println("Warning: Error reading file " + path + ". Skipping.");
            }
        }
        return trajectory;
    }
}
