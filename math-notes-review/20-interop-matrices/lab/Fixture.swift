import Foundation
import CryptoKit

// Test adapter only. The runner uses base64 fields with a detached nonce.
enum InvalidFixture: Error { case invalid }
func bytes(_ text: Substring) throws -> Data {
    guard let data = Data(base64Encoded: String(text)) else { throw InvalidFixture.invalid }
    return data
}
func run() throws {
    let mode = CommandLine.arguments[1]
    while let row = readLine() {
        let p = row.split(separator: "\t", omittingEmptySubsequences: false)
        guard p.count == 4 else { throw InvalidFixture.invalid }
        let raw = try bytes(p[0]), iv = try bytes(p[1])
        guard raw.count == 32 && iv.count == 12 else { throw InvalidFixture.invalid }
        let key = SymmetricKey(data: raw)
        let nonce = try AES.GCM.Nonce(data: iv)
        let aad = try bytes(p[2]), data = try bytes(p[3])
        let out: Data
        switch mode {
        case "seal":
            let box = try AES.GCM.seal(data, using: key, nonce: nonce, authenticating: aad)
            out = box.ciphertext + box.tag
        case "open":
            guard data.count >= 16 else { throw InvalidFixture.invalid }
            let box = try AES.GCM.SealedBox(nonce: nonce, ciphertext: data.dropLast(16), tag: data.suffix(16))
            out = try AES.GCM.open(box, using: key, authenticating: aad)
        default:
            throw InvalidFixture.invalid
        }
        print(out.base64EncodedString())
    }
}
do { try run() } catch { exit(1) }
