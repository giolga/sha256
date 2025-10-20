#include <iostream>
#include <string>
#include <vector>
#include <bitset>
#include <cstdint> //uint32_t
#include <array> // K
#include <sstream>
#include <iomanip>
using namespace  std;

const array<uint32_t, 64> K = {
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5,
    0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3,
    0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc,
    0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
    0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13,
    0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3,
    0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5,
    0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208,
    0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2
};

string binary_value(int ascii_value) { // step 1
    string bin = "";
    
    while (ascii_value > 0) {
        bin = to_string(ascii_value % 2) + bin;
        ascii_value /= 2;
    }

    bin = string(8 - bin.length(), '0') + bin;
    return bin;
}

string message_padding(string incoming_bits) { // step 2
    string output = incoming_bits + '1';

    int zeros = (448 - (output.length() % 512));
    if (zeros < 0) {
        zeros += 512;
    }
    
    output += string(zeros, '0');
    
    return output;
}

string sixty_four_representation(int bits) { // step 3
    string sixty_four_bits = "";
    
    while (bits > 0)
    {
        sixty_four_bits = to_string(bits % 2) + sixty_four_bits;
        bits /= 2;
    }

    if (sixty_four_bits.length() < 64) {
        sixty_four_bits = string(64 - sixty_four_bits.length(), '0') + sixty_four_bits;
    }
    
    return sixty_four_bits;
}

vector<string> define_blocks(string padded_message) { // step 4
    vector<string> blocks;
    int n = padded_message.length() / 512;

    for (size_t i = 0; i < padded_message.length(); i += 512) {
        blocks.push_back(padded_message.substr(i, 512));
    }

    return blocks;
}

uint32_t  right_rotate(uint32_t  value, int bits) { // step 5.1
    return (value >> bits) | (value << (32 - bits));
}

vector<uint32_t> message_schedule(string block) { // step 5.2
    vector<uint32_t> W(64);

    // First 16 words: convert 32-bit binary strings to uint32_t
    for (int i = 0; i < 16; i++) {
        string binary = block.substr(i * 32, 32);
        W[i] = bitset<32>(binary).to_ulong(); // Convert binary string to unsigned int
    }

    // Remaining 48 words
    for (int i = 16; i < 64; i++) {
        unsigned int s0 = right_rotate(W[i - 15], 7) ^ right_rotate(W[i - 15], 18) ^ (W[i - 15] >> 3);
        unsigned int s1 = right_rotate(W[i - 2], 17) ^ right_rotate(W[i - 2], 19) ^ (W[i - 2] >> 10);
        W[i] = W[i - 16] + s0 + W[i - 7] + s1;
    }

    return W;
}

void compression_loop(vector<unsigned int> W, uint32_t& H0, uint32_t& H1, uint32_t& H2, uint32_t& H3, uint32_t& H4, uint32_t& H5, uint32_t& H6, uint32_t& H7) { // step 6
    uint32_t a = H0, b = H1, c = H2, d = H3;
    uint32_t e = H4, f = H5, g = H6, h = H7;

    for(int i = 0; i < 64; i++) {
        uint32_t S1 = right_rotate(e, 6) ^ right_rotate(e, 11) ^ right_rotate(e, 25);
        unsigned int ch = (e & f) ^ (~e & g);
        unsigned temp1 = h + S1 + ch + K[i] + W[i];

        uint32_t S0 = right_rotate(a, 2) ^ right_rotate(a, 13) ^ right_rotate(a, 22);
        uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
        uint32_t temp2 = S0 + maj;

        h = g;
        g = f;
        f = e;
        e = d + temp1;
        d = c;
        c = b;
        b = a;
        a = temp1 + temp2;
    }

    H0 += a;
    H1 += b;
    H2 += c;
    H3 += d;
    H4 += e;
    H5 += f;
    H6 += g;
    H7 += h;
}

string get_final_hash(uint32_t H0, uint32_t H1, uint32_t H2, uint32_t H3, uint32_t H4, uint32_t H5, uint32_t H6, uint32_t H7) {
    ostringstream oss;

    // Format each hash value as 8-digit hex with leading zeros
    oss << hex << setfill('0');
    oss << setw(8) << H0;
    oss << setw(8) << H1;
    oss << setw(8) << H2;
    oss << setw(8) << H3;
    oss << setw(8) << H4;
    oss << setw(8) << H5;
    oss << setw(8) << H6;
    oss << setw(8) << H7;

    return oss.str();
}

string sha256(string input) {
    // Initial Hash Values (H0 - H7)
    uint32_t H0 = 0x6a09e667;
    uint32_t H1 = 0xbb67ae85;
    uint32_t H2 = 0x3c6ef372;
    uint32_t H3 = 0xa54ff53a;
    uint32_t H4 = 0x510e527f;
    uint32_t H5 = 0x9b05688c;
    uint32_t H6 = 0x1f83d9ab;
    uint32_t H7 = 0x5be0cd19;

    vector<string> message_bits;
    string bin = "";

    // cout << "Input length: " << input.length() << " bytes" << endl;
    for(unsigned char c : input) {
        // cout << c << "' ";
        string binary = binary_value(c);
        bin += binary;
        message_bits.push_back(binary);
    }

    string padded_message = message_padding(bin) + sixty_four_representation(input.length() * 8);
    vector<string> blocks = define_blocks(padded_message);

    for(const auto& block : blocks) {
        vector<unsigned int> W = message_schedule(block);
        compression_loop(W, H0, H1, H2, H3, H4, H5, H6, H7);
    }

    string final_hash = get_final_hash(H0, H1, H2, H3, H4, H5, H6, H7);
    return "SHA-256: " + final_hash;
}

int main() {
    string input;
    cin >> input;

    cout << sha256(input);
    
    return 0;
}