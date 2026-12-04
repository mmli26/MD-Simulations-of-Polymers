package analysis;

import core.Monomer;
import core.Polymer;
import core.Vector;
import java.io.IOException;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.concurrent.*;
import static core.FileUtils.readDumpFile;

public class POQ {
    public Map<Double, Double> calcPOQ(List<String> filePaths, List<Double> qValues, int nn) {
        ConcurrentMap<Double, Double> pqSums = new ConcurrentHashMap<>();
        qValues.forEach(q -> pqSums.put(q, 0.0));
        
        java.util.concurrent.atomic.AtomicLong chainCount = new java.util.concurrent.atomic.AtomicLong();
        ExecutorService executor = Executors.newFixedThreadPool(Runtime.getRuntime().availableProcessors());
        
        for (String filePath : filePaths) {
            executor.submit(() -> {
                try {
                    List<Polymer> snapshot = readDumpFile(filePath, nn);
                    chainCount.addAndGet(snapshot.size());
                    for(Polymer p : snapshot) {
                        ArrayList<Monomer> monomers = p.getMonomers();
                        for (int m1 = 0; m1 < monomers.size(); m1++) {
                            for (int m2 = 0; m2 < monomers.size(); m2++) {
                                double r_ij = monomers.get(m1).getPosition().sub(monomers.get(m2).getPosition()).magnitude();
                                for (double q : qValues) {
                                    double term = (r_ij < 1e-9) ? 1.0 : Math.sin(q * r_ij) / (q * r_ij);
                                    pqSums.merge(q, term, Double::sum);
                                }
                            }
                        }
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
        
        ConcurrentSkipListMap<Double, Double> finalPq = new ConcurrentSkipListMap<>();
        // Average over every chain in every snapshot: P(q) = <(1/N^2) sum_ij sin(q r_ij)/(q r_ij)>
        double normalizationFactor = (double) nn * nn * chainCount.get();
        if (normalizationFactor == 0) return finalPq;

        for (double q : pqSums.keySet()) {
            finalPq.put(q, pqSums.get(q) / normalizationFactor);
        }
        return finalPq;
    }
}
