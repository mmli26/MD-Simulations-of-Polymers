package analysis;

import core.Monomer;
import core.Polymer;
import core.Vector;
import java.io.IOException;
import java.util.List;
import java.util.concurrent.*;
import static core.FileUtils.readDumpFile;

public class qTensor {
    public double calcQTensor(List<String> filePaths, int nn) {
        double[] q_total = new double[6];
        long[] totalBonds = {0};
        
        ExecutorService executor = Executors.newFixedThreadPool(Runtime.getRuntime().availableProcessors());
        
        for (String filePath : filePaths) {
            executor.submit(() -> {
                try {
                    List<Polymer> snapshot = readDumpFile(filePath, nn);
                    double[] q_local = new double[6];
                    long bonds_local = 0;
                    for (Polymer p : snapshot) {
                        for (int m = 0; m < p.getMonomers().size() - 1; m++) {
                            Vector bond = p.getMonomers().get(m+1).getPosition().sub(p.getMonomers().get(m).getPosition()).normalize();
                            q_local[0] += 1.5 * bond.getX() * bond.getX() - 0.5;
                            q_local[1] += 1.5 * bond.getY() * bond.getY() - 0.5;
                            q_local[2] += 1.5 * bond.getZ() * bond.getZ() - 0.5;
                            q_local[3] += 1.5 * bond.getX() * bond.getY();
                            q_local[4] += 1.5 * bond.getX() * bond.getZ();
                            q_local[5] += 1.5 * bond.getY() * bond.getZ();
                            bonds_local++;
                        }
                    }
                    synchronized(q_total) {
                        for(int i=0; i<6; i++) q_total[i] += q_local[i];
                        totalBonds[0] += bonds_local;
                    }
                } catch (IOException e) {
                    // Skip file on error
                }
            });
        }

        executor.shutdown();
        try {
            executor.awaitTermination(Long.MAX_VALUE, TimeUnit.NANOSECONDS);
        } catch (InterruptedException e) {
            e.printStackTrace();
        }

        if (totalBonds[0] == 0) return 0.0;
        
        double[][] Q = new double[3][3];
        for(int i=0; i<6; i++) q_total[i] /= totalBonds[0];
        Q[0][0] = q_total[0]; Q[1][1] = q_total[1]; Q[2][2] = q_total[2];
        Q[0][1] = Q[1][0] = q_total[3]; Q[0][2] = Q[2][0] = q_total[4]; Q[1][2] = Q[2][1] = q_total[5];

        return findLargestEigenvalue(Q);
    }
    
    private double findLargestEigenvalue(double[][] matrix) {
        Vector b = new Vector(Math.random(), Math.random(), Math.random()).normalize();
        for (int i = 0; i < 30; i++) {
            b = multiply(matrix, b).normalize();
        }
        return multiply(matrix, b).magnitude();
    }

    private Vector multiply(double[][] matrix, Vector vec) {
        double x = matrix[0][0] * vec.getX() + matrix[0][1] * vec.getY() + matrix[0][2] * vec.getZ();
        double y = matrix[1][0] * vec.getX() + matrix[1][1] * vec.getY() + matrix[1][2] * vec.getZ();
        double z = matrix[2][0] * vec.getX() + matrix[2][1] * vec.getY() + matrix[2][2] * vec.getZ();
        return new Vector(x, y, z);
    }
}
