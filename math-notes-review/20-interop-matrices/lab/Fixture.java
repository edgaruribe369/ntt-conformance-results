import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.Base64;
import javax.crypto.Cipher;
import javax.crypto.spec.GCMParameterSpec;
import javax.crypto.spec.SecretKeySpec;

// Line protocol for the local runner. No files or network connections.
public final class Fixture {
    public static void main(String[] args) throws Exception {
        Cipher cipher = Cipher.getInstance("AES/GCM/NoPadding");
        if (args[0].equals("version")) {
            System.out.println(System.getProperty("java.runtime.version") + " / " +
                cipher.getProvider().getName() + " " + cipher.getProvider().getVersionStr());
            return;
        }
        int op = switch (args[0]) {
            case "seal" -> Cipher.ENCRYPT_MODE;
            case "open" -> Cipher.DECRYPT_MODE;
            default -> throw new IllegalArgumentException();
        };
        var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
        var decoder = Base64.getDecoder();
        for (String line; (line = in.readLine()) != null; ) {
            String[] parts = line.split("\t", -1);
            byte[] raw = decoder.decode(parts[0]);
            byte[] nonce = decoder.decode(parts[1]);
            if (raw.length != 32 || nonce.length != 12) throw new IllegalArgumentException();
            cipher.init(op, new SecretKeySpec(raw, "AES"), new GCMParameterSpec(128, nonce));
            cipher.updateAAD(decoder.decode(parts[2]));
            System.out.println(Base64.getEncoder().encodeToString(cipher.doFinal(decoder.decode(parts[3]))));
        }
    }
}
