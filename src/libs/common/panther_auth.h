/**
 * @file panther_auth.h
 * @brief optional hmac signing of panther master/agent messages.
 *
 * off unless ++panther_secret is set. when it is set, master and agents:
 *   1. turn the secret into a 32 byte base key with pbkdf2-hmac-sha256 (once, at startup)
 *   2. run a short handshake on every new connection: each side sends 32 random bytes and
 *      proves it holds the base key. both then compute two session keys (one per direction)
 *      from the base key and both random values, so every connection has its own keys and
 *      nothing recorded on one connection is any good on another
 *   3. sign every message with two 16 byte tags (one over the header, one over the data),
 *      each covering a per-direction message counter so a replayed, dropped or reordered
 *      message fails its check
 *
 * the secret itself never goes over the wire. this stops forged and tampered messages; it
 * does not hide them - parameter values, results and files are still readable on the wire.
 *
 * with the option off nothing here is used and the wire format is exactly the old one, so
 * old and new builds still mix.
 */
#ifndef PANTHER_AUTH_H_
#define PANTHER_AUTH_H_

#include <array>
#include <cstdint>
#include <cstddef>
#include <string>
#include <vector>

namespace panther_auth
{
	// base key, session keys and random handshake values are all 32 bytes; tags are 16
	typedef std::array<uint8_t, 32> Key;
	typedef std::array<uint8_t, 16> Tag;

	// the first 5 bytes of every message. the old unsigned protocol uses the legacy code
	// (1,3,5,7,9); signed messages use their own (2,4,6,8,10) so a mismatch fails on the very
	// first read with a clear message instead of misreading the tag bytes as header
	const int8_t* legacy_code();
	const int8_t* signed_code();
	size_t code_len();

	class Sha256
	{
	public:
		Sha256();
		void update(const uint8_t* data, size_t len);
		std::array<uint8_t, 32> finish();
	private:
		void block(const uint8_t* p);
		uint32_t h[8];
		uint8_t buf[64];
		size_t buf_len;
		uint64_t total_len;
	};

	class HmacSha256
	{
	public:
		HmacSha256(const uint8_t* key, size_t key_len);
		void update(const uint8_t* data, size_t len);
		std::array<uint8_t, 32> finish();
	private:
		Sha256 inner;
		uint8_t okey[64];
	};

	std::array<uint8_t, 32> sha256(const uint8_t* data, size_t len);
	std::array<uint8_t, 32> hmac_sha256(const uint8_t* key, size_t key_len, const uint8_t* data, size_t len);
	std::vector<uint8_t> pbkdf2_hmac_sha256(const std::string& password, const std::string& salt,
		int iterations, size_t out_len);

	// compares all n bytes whatever they hold, so the time taken says nothing about how many
	// leading bytes matched
	bool equal_ct(const uint8_t* a, const uint8_t* b, size_t n);

	// random bytes from the operating system. throws if the os source cant be read - there
	// is no safe fallback
	void random_bytes(uint8_t* out, size_t n);

	// secret -> base key. throws if the secret is shorter than min_len: the secret is the only
	// thing standing between an attacker and a forged message, and a short one can be guessed
	// offline from one recorded message. the iteration count makes each guess cost real time.
	// master and agents must use the same iterations, so only change it with a protocol bump
	Key derive_base_key(const std::string& secret, size_t min_len = 20, int iterations = 200000);

	// one connection's signing state. the master keeps one per agent, the agent keeps one.
	struct Session
	{
		bool active = false;
		Key k_send{};
		Key k_recv{};
		// the counter only moves on after a whole message has been sent (or received and
		// checked), so a retried send carries the same counter and tag as the first try
		uint64_t send_ctr = 0;
		uint64_t recv_ctr = 0;
	};

	// tag = first 16 bytes of hmac(key, counter | part | bytes). part is 'h' for the header
	// and 'd' for the data, so a header tag can never pass as a data tag
	Tag message_tag(const Key& key, uint64_t counter, char part, const uint8_t* bytes, size_t len);

	// handshake. both return true on success with sess filled in and active; on failure
	// they return false and msg says why in plain words.
	// timeout_ms bounds each wait for the other side; the agent's first wait (for the
	// master's opening message) uses first_timeout_ms, where < 0 means wait as long as it takes
	bool master_handshake(int sockfd, const Key& base_key, Session& sess, int timeout_ms, std::string& msg);

	// the master's side of the handshake in two steps that never touch a socket, so the
	// master can wait for an agent's reply in its normal message loop instead of stopping
	// everything until it arrives. master_handshake() above is the same thing, blocking.
	struct MasterHandshake
	{
		Key nm{};                   // the master's random value, sent in the opening message
		std::vector<uint8_t> got;   // the agent's reply so far
	};
	// starts a handshake: fills hs and returns the opening message to send to the agent
	std::vector<uint8_t> master_hello(MasterHandshake& hs);
	// how many more bytes of the agent's reply are still to come. read no more than this, so
	// nothing that follows the reply is taken by mistake
	size_t master_reply_needed(const MasterHandshake& hs);
	// feed bytes of the agent's reply as they arrive. returns
	//   0 - need more bytes
	//   1 - agent proved it holds the secret: sess is filled in and active, send out to the agent
	//  -1 - refused: msg says why; send out to the agent if it is not empty, then close
	int master_take_reply(MasterHandshake& hs, const uint8_t* bytes, size_t n, const Key& base_key,
		Session& sess, std::vector<uint8_t>& out, std::string& msg);
	// what to say about an agent that went quiet or closed before its reply was complete
	std::string master_incomplete_reply_msg(const MasterHandshake& hs, const std::string& why);
	bool agent_handshake(int sockfd, const Key& base_key, Session& sess, int first_timeout_ms,
		int timeout_ms, std::string& msg);
}

#endif /* PANTHER_AUTH_H_ */
