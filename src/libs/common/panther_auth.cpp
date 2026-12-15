/**
 * @file panther_auth.cpp
 * @brief optional hmac signing of panther messages - see panther_auth.h.
 *
 * sha-256 (FIPS 180-4), hmac (RFC 2104) and pbkdf2 (RFC 8018) are written out here rather
 * than pulled from a crypto library: the build has no openssl and adding one to three
 * operating systems is not worth it for three small, well specified functions. they are
 * checked against the published test vectors in pestpp-selftest.
 */
#include "network_wrapper.h"
#include "panther_auth.h"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <sstream>

#ifdef OS_WIN
#include <bcrypt.h>
#endif

using namespace std;

namespace panther_auth
{

const int8_t* legacy_code()
{
	static const int8_t code[5] = { 1, 3, 5, 7, 9 };
	return code;
}

const int8_t* signed_code()
{
	static const int8_t code[5] = { 2, 4, 6, 8, 10 };
	return code;
}

size_t code_len()
{
	return 5;
}

// ---------------------------------------------------------------- sha-256

static inline uint32_t rotr(uint32_t x, int n) { return (x >> n) | (x << (32 - n)); }

Sha256::Sha256() : buf_len(0), total_len(0)
{
	const uint32_t h0[8] = { 0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
		0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19 };
	memcpy(h, h0, sizeof(h));
}

void Sha256::block(const uint8_t* p)
{
	static const uint32_t k[64] = {
		0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
		0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
		0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
		0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
		0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
		0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
		0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
		0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2 };
	uint32_t w[64];
	for (int i = 0; i < 16; ++i)
		w[i] = (uint32_t(p[4 * i]) << 24) | (uint32_t(p[4 * i + 1]) << 16) |
		(uint32_t(p[4 * i + 2]) << 8) | uint32_t(p[4 * i + 3]);
	for (int i = 16; i < 64; ++i)
	{
		uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
		uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
		w[i] = w[i - 16] + s0 + w[i - 7] + s1;
	}
	uint32_t a = h[0], b = h[1], c = h[2], d = h[3], e = h[4], f = h[5], g = h[6], hh = h[7];
	for (int i = 0; i < 64; ++i)
	{
		uint32_t S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
		uint32_t ch = (e & f) ^ (~e & g);
		uint32_t t1 = hh + S1 + ch + k[i] + w[i];
		uint32_t S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
		uint32_t mj = (a & b) ^ (a & c) ^ (b & c);
		uint32_t t2 = S0 + mj;
		hh = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
	}
	h[0] += a; h[1] += b; h[2] += c; h[3] += d; h[4] += e; h[5] += f; h[6] += g; h[7] += hh;
}

void Sha256::update(const uint8_t* data, size_t len)
{
	total_len += len;
	while (len > 0)
	{
		if (buf_len == 0 && len >= 64)
		{
			block(data);
			data += 64;
			len -= 64;
			continue;
		}
		size_t take = min(len, size_t(64) - buf_len);
		memcpy(buf + buf_len, data, take);
		buf_len += take;
		data += take;
		len -= take;
		if (buf_len == 64)
		{
			block(buf);
			buf_len = 0;
		}
	}
}

array<uint8_t, 32> Sha256::finish()
{
	uint64_t bits = total_len * 8;
	uint8_t pad = 0x80;
	update(&pad, 1);
	uint8_t zero = 0;
	while (buf_len != 56)
		update(&zero, 1);
	uint8_t len_be[8];
	for (int i = 0; i < 8; ++i)
		len_be[i] = uint8_t(bits >> (56 - 8 * i));
	update(len_be, 8);
	array<uint8_t, 32> out;
	for (int i = 0; i < 8; ++i)
	{
		out[4 * i] = uint8_t(h[i] >> 24);
		out[4 * i + 1] = uint8_t(h[i] >> 16);
		out[4 * i + 2] = uint8_t(h[i] >> 8);
		out[4 * i + 3] = uint8_t(h[i]);
	}
	return out;
}

array<uint8_t, 32> sha256(const uint8_t* data, size_t len)
{
	Sha256 s;
	s.update(data, len);
	return s.finish();
}

// ---------------------------------------------------------------- hmac / pbkdf2

HmacSha256::HmacSha256(const uint8_t* key, size_t key_len)
{
	uint8_t k[64];
	memset(k, 0, sizeof(k));
	if (key_len > 64)
	{
		array<uint8_t, 32> kh = sha256(key, key_len);
		memcpy(k, kh.data(), kh.size());
	}
	else if (key_len > 0)
		memcpy(k, key, key_len);
	uint8_t ikey[64];
	for (int i = 0; i < 64; ++i)
	{
		ikey[i] = k[i] ^ 0x36;
		okey[i] = k[i] ^ 0x5c;
	}
	inner.update(ikey, 64);
}

void HmacSha256::update(const uint8_t* data, size_t len)
{
	inner.update(data, len);
}

array<uint8_t, 32> HmacSha256::finish()
{
	array<uint8_t, 32> ih = inner.finish();
	Sha256 outer;
	outer.update(okey, 64);
	outer.update(ih.data(), ih.size());
	return outer.finish();
}

array<uint8_t, 32> hmac_sha256(const uint8_t* key, size_t key_len, const uint8_t* data, size_t len)
{
	HmacSha256 m(key, key_len);
	m.update(data, len);
	return m.finish();
}

vector<uint8_t> pbkdf2_hmac_sha256(const string& password, const string& salt, int iterations, size_t out_len)
{
	if (iterations < 1)
		throw runtime_error("pbkdf2_hmac_sha256: iterations must be >= 1");
	const uint8_t* pw = reinterpret_cast<const uint8_t*>(password.data());
	vector<uint8_t> out;
	out.reserve(out_len);
	for (uint32_t blk = 1; out.size() < out_len; ++blk)
	{
		HmacSha256 m(pw, password.size());
		m.update(reinterpret_cast<const uint8_t*>(salt.data()), salt.size());
		uint8_t be[4] = { uint8_t(blk >> 24), uint8_t(blk >> 16), uint8_t(blk >> 8), uint8_t(blk) };
		m.update(be, 4);
		array<uint8_t, 32> u = m.finish();
		array<uint8_t, 32> t = u;
		for (int i = 1; i < iterations; ++i)
		{
			u = hmac_sha256(pw, password.size(), u.data(), u.size());
			for (size_t j = 0; j < t.size(); ++j)
				t[j] ^= u[j];
		}
		for (size_t j = 0; j < t.size() && out.size() < out_len; ++j)
			out.push_back(t[j]);
	}
	return out;
}

bool equal_ct(const uint8_t* a, const uint8_t* b, size_t n)
{
	uint8_t diff = 0;
	for (size_t i = 0; i < n; ++i)
		diff |= uint8_t(a[i] ^ b[i]);
	return diff == 0;
}

void random_bytes(uint8_t* out, size_t n)
{
	if (n == 0)
		return;
#ifdef OS_WIN
	NTSTATUS st = BCryptGenRandom(NULL, out, ULONG(n), BCRYPT_USE_SYSTEM_PREFERRED_RNG);
	if (st != 0)
		throw runtime_error("panther_auth: could not get random bytes from the os (BCryptGenRandom)");
#else
	// not std::random_device - some compilers make it predictable
	FILE* f = fopen("/dev/urandom", "rb");
	if (f == nullptr)
		throw runtime_error("panther_auth: could not open /dev/urandom for random bytes");
	size_t got = fread(out, 1, n, f);
	fclose(f);
	if (got != n)
		throw runtime_error("panther_auth: could not read enough random bytes from /dev/urandom");
#endif
}

Key derive_base_key(const string& secret, size_t min_len, int iterations)
{
	if (secret.size() < min_len)
	{
		stringstream ss;
		ss << "panther_secret is too short: " << secret.size() << " characters, at least " << min_len
			<< " are needed. use a long random string - it is the only thing stopping someone else"
			<< " from sending messages to your master or agents";
		throw runtime_error(ss.str());
	}
	// the salt is fixed and public on purpose: master and agents have to arrive at the same key
	// from the secret alone. the version in it is what to bump if the recipe ever changes
	vector<uint8_t> k = pbkdf2_hmac_sha256(secret, "pestpp-panther-v1", iterations, 32);
	Key key;
	memcpy(key.data(), k.data(), key.size());
	return key;
}

Tag message_tag(const Key& key, uint64_t counter, char part, const uint8_t* bytes, size_t len)
{
	// little-endian counter, written byte by byte so both ends agree whatever the machine
	uint8_t ctr[8];
	for (int i = 0; i < 8; ++i)
		ctr[i] = uint8_t(counter >> (8 * i));
	HmacSha256 m(key.data(), key.size());
	m.update(ctr, 8);
	uint8_t p = uint8_t(part);
	m.update(&p, 1);
	if (len > 0)
		m.update(bytes, len);
	array<uint8_t, 32> full = m.finish();
	Tag t;
	memcpy(t.data(), full.data(), t.size());
	return t;
}

// ---------------------------------------------------------------- handshake

// labelled hmac over both handshake values - gives each proof and session key its own value
static Key labelled(const Key& base_key, const string& label, const Key& nm, const Key& nw)
{
	HmacSha256 m(base_key.data(), base_key.size());
	m.update(reinterpret_cast<const uint8_t*>(label.data()), label.size());
	m.update(nm.data(), nm.size());
	m.update(nw.data(), nw.size());
	array<uint8_t, 32> full = m.finish();
	Key k;
	memcpy(k.data(), full.data(), k.size());
	return k;
}

// wait until the socket has something to read. 1 = readable, 0 = timed out, -1 = error.
// timeout_ms < 0 waits as long as it takes
static int wait_readable(int sockfd, int timeout_ms)
{
	fd_set rfds;
	FD_ZERO(&rfds);
	FD_SET(sockfd, &rfds);
	struct timeval tv;
	struct timeval* tvp = nullptr;
	if (timeout_ms >= 0)
	{
		tv.tv_sec = timeout_ms / 1000;
		tv.tv_usec = (timeout_ms % 1000) * 1000;
		tvp = &tv;
	}
	int n = w_select(sockfd + 1, &rfds, NULL, NULL, tvp);
	if (n < 0)
		return -1;
	return n > 0 ? 1 : 0;
}

// read exactly n bytes, giving up after timeout_ms in total. a peer that sends part of a
// message and then goes quiet can't hold the master up past the timeout. why is set to
// "closed", "timeout" or "error" on failure
static bool recv_exact(int sockfd, uint8_t* buf, size_t n, int timeout_ms, string& why)
{
	auto start = chrono::steady_clock::now();
	size_t got = 0;
	while (got < n)
	{
		int remaining = -1;
		if (timeout_ms >= 0)
		{
			long long used = chrono::duration_cast<chrono::milliseconds>(chrono::steady_clock::now() - start).count();
			remaining = int(max(0LL, (long long)timeout_ms - used));
		}
		int r = wait_readable(sockfd, remaining);
		if (r == 0)
		{
			why = "timeout";
			return false;
		}
		if (r < 0)
		{
			why = "error";
			return false;
		}
		int k = w_recv(sockfd, reinterpret_cast<int8_t*>(buf + got), int64_t(n - got), 0);
		if (k == 0)
		{
			why = "closed";
			return false;
		}
		if (k < 0)
		{
			why = "error";
			return false;
		}
		got += size_t(k);
	}
	return true;
}

static bool send_all(int sockfd, const vector<uint8_t>& msg)
{
	int64_t len = int64_t(msg.size());
	int n = w_sendall(sockfd, reinterpret_cast<int8_t*>(const_cast<uint8_t*>(msg.data())), &len);
	return n > 0 && len == int64_t(msg.size());
}

static vector<uint8_t> start_msg(char type)
{
	vector<uint8_t> m(signed_code(), signed_code() + code_len());
	m.push_back(uint8_t(type));
	return m;
}

// reads the 5 byte code at the start of a handshake message. returns "" if it is the signed
// code, otherwise what went wrong ("legacy", "unknown", or recv_exact's reason)
static string read_code(int sockfd, int timeout_ms)
{
	uint8_t code[5];
	string why;
	if (!recv_exact(sockfd, code, code_len(), timeout_ms, why))
		return why;
	if (memcmp(code, signed_code(), code_len()) == 0)
		return "";
	if (memcmp(code, legacy_code(), code_len()) == 0)
		return "legacy";
	return "unknown";
}

vector<uint8_t> master_hello(MasterHandshake& hs)
{
	const uint8_t version = 1;
	hs = MasterHandshake();
	random_bytes(hs.nm.data(), hs.nm.size());
	// 1. master -> agent: code | 'H' | version | master random value
	vector<uint8_t> m1 = start_msg('H');
	m1.push_back(version);
	m1.insert(m1.end(), hs.nm.begin(), hs.nm.end());
	return m1;
}

// 2. agent -> master: code | 'R' | agent random value | agent proof
static size_t master_reply_len()
{
	return code_len() + 1 + 32 + 32;
}

size_t master_reply_needed(const MasterHandshake& hs)
{
	return hs.got.size() >= master_reply_len() ? 0 : master_reply_len() - hs.got.size();
}

string master_incomplete_reply_msg(const MasterHandshake& hs, const string& why)
{
	// nothing at all, or not even the code: most likely an agent without the secret, or
	// something that is not an agent at all
	if (hs.got.size() < code_len())
		return "agent " + string(why == "timeout" ? "said nothing" : "closed the connection") +
			" during the hmac handshake - most likely it has no panther_secret set or is an older pest++ build";
	return "agent's hmac handshake reply was cut short (" + why + ")";
}

int master_take_reply(MasterHandshake& hs, const uint8_t* bytes, size_t n, const Key& base_key,
	Session& sess, vector<uint8_t>& out, string& msg)
{
	out.clear();
	size_t take = min(n, master_reply_needed(hs));
	size_t before = hs.got.size();
	hs.got.insert(hs.got.end(), bytes, bytes + take);
	// the code can be judged as soon as it is in, so a wrong one is turned away at once
	if ((before < code_len()) && (hs.got.size() >= code_len()))
	{
		if (memcmp(hs.got.data(), legacy_code(), code_len()) == 0)
		{
			msg = "agent answered with the old, unsigned protocol - it has no panther_secret set or is an older pest++ build";
			return -1;
		}
		if (memcmp(hs.got.data(), signed_code(), code_len()) != 0)
		{
			msg = "agent sent something that is not a pest++ panther message";
			return -1;
		}
	}
	if (master_reply_needed(hs) > 0)
		return 0;
	const uint8_t* rest = hs.got.data() + code_len();
	if (rest[0] != uint8_t('R'))
	{
		msg = "agent's hmac handshake reply was the wrong message type";
		return -1;
	}
	Key nw;
	memcpy(nw.data(), rest + 1, nw.size());
	Key want = labelled(base_key, "pestpp-panther-v1 agent proof", hs.nm, nw);
	if (!equal_ct(want.data(), rest + 1 + 32, want.size()))
	{
		// tell the agent so it can say so plainly rather than just seeing a closed socket
		out = start_msg('X');
		msg = "agent's hmac proof failed - its panther_secret does not match this master's";
		return -1;
	}
	// 3. master -> agent: code | 'C' | master proof
	Key proof = labelled(base_key, "pestpp-panther-v1 master proof", hs.nm, nw);
	out = start_msg('C');
	out.insert(out.end(), proof.begin(), proof.end());
	sess = Session();
	sess.k_send = labelled(base_key, "pestpp-panther-v1 master to agent", hs.nm, nw);
	sess.k_recv = labelled(base_key, "pestpp-panther-v1 agent to master", hs.nm, nw);
	sess.active = true;
	return 1;
}

bool master_handshake(int sockfd, const Key& base_key, Session& sess, int timeout_ms, string& msg)
{
	sess = Session();
	MasterHandshake hs;
	if (!send_all(sockfd, master_hello(hs)))
	{
		msg = "could not send the hmac handshake to the agent";
		return false;
	}
	auto start = chrono::steady_clock::now();
	while (true)
	{
		int remaining = -1;
		if (timeout_ms >= 0)
		{
			long long used = chrono::duration_cast<chrono::milliseconds>(chrono::steady_clock::now() - start).count();
			remaining = int(max(0LL, (long long)timeout_ms - used));
		}
		int r = wait_readable(sockfd, remaining);
		if (r <= 0)
		{
			msg = master_incomplete_reply_msg(hs, r == 0 ? "timeout" : "error");
			return false;
		}
		uint8_t buf[128];
		size_t want = min(sizeof(buf), master_reply_needed(hs));
		int k = w_recv(sockfd, reinterpret_cast<int8_t*>(buf), int64_t(want), 0);
		if (k <= 0)
		{
			msg = master_incomplete_reply_msg(hs, k == 0 ? "closed" : "error");
			return false;
		}
		Session s;
		vector<uint8_t> out;
		int res = master_take_reply(hs, buf, size_t(k), base_key, s, out, msg);
		if (res == 0)
			continue;
		bool sent = out.empty() || send_all(sockfd, out);
		if (res < 0)
			return false;
		if (!sent)
		{
			msg = "could not send the hmac handshake confirmation to the agent";
			return false;
		}
		sess = s;
		return true;
	}
}

bool agent_handshake(int sockfd, const Key& base_key, Session& sess, int first_timeout_ms, int timeout_ms, string& msg)
{
	const uint8_t version = 1;
	sess = Session();

	// 1. wait for the master's opening message
	string c = read_code(sockfd, first_timeout_ms);
	if (c == "legacy")
	{
		msg = "master is using the old, unsigned protocol - it has no panther_secret set or is an older pest++ build";
		return false;
	}
	if (c == "unknown")
	{
		msg = "master sent something that is not a pest++ panther message";
		return false;
	}
	if (!c.empty())
	{
		msg = "no hmac handshake from the master (" + c + ")";
		return false;
	}
	uint8_t head[2];
	string why;
	if (!recv_exact(sockfd, head, 2, timeout_ms, why) || head[0] != uint8_t('H'))
	{
		msg = "master's hmac handshake was cut short or the wrong message type";
		return false;
	}
	if (head[1] != version)
	{
		stringstream ss;
		ss << "master uses hmac handshake version " << int(head[1]) << ", this agent uses " << int(version)
			<< " - use matching pest++ builds";
		msg = ss.str();
		return false;
	}
	Key nm, nw;
	if (!recv_exact(sockfd, nm.data(), nm.size(), timeout_ms, why))
	{
		msg = "master's hmac handshake was cut short (" + why + ")";
		return false;
	}

	// 2. agent -> master: code | 'R' | agent random value | agent proof
	random_bytes(nw.data(), nw.size());
	Key proof = labelled(base_key, "pestpp-panther-v1 agent proof", nm, nw);
	vector<uint8_t> m2 = start_msg('R');
	m2.insert(m2.end(), nw.begin(), nw.end());
	m2.insert(m2.end(), proof.begin(), proof.end());
	if (!send_all(sockfd, m2))
	{
		msg = "could not send the hmac handshake reply to the master";
		return false;
	}

	// 3. master's verdict
	c = read_code(sockfd, timeout_ms);
	if (!c.empty())
	{
		msg = "master " + string(c == "timeout" ? "said nothing" : "closed the connection") +
			" after this agent's hmac proof - most likely the panther_secret does not match the master's";
		return false;
	}
	uint8_t type;
	if (!recv_exact(sockfd, &type, 1, timeout_ms, why))
	{
		msg = "master's hmac handshake confirmation was cut short (" + why + ")";
		return false;
	}
	if (type == uint8_t('X'))
	{
		msg = "master rejected this agent - the panther_secret does not match the master's";
		return false;
	}
	if (type != uint8_t('C'))
	{
		msg = "master's hmac handshake confirmation was the wrong message type";
		return false;
	}
	uint8_t mproof[32];
	if (!recv_exact(sockfd, mproof, sizeof(mproof), timeout_ms, why))
	{
		msg = "master's hmac handshake confirmation was cut short (" + why + ")";
		return false;
	}
	Key want = labelled(base_key, "pestpp-panther-v1 master proof", nm, nw);
	if (!equal_ct(want.data(), mproof, want.size()))
	{
		msg = "master's hmac proof failed - it does not hold the same panther_secret (or is not the real master)";
		return false;
	}
	sess.k_send = labelled(base_key, "pestpp-panther-v1 agent to master", nm, nw);
	sess.k_recv = labelled(base_key, "pestpp-panther-v1 master to agent", nm, nw);
	sess.active = true;
	return true;
}

}
