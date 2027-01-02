/**
 * @file network_package.cpp
 * @brief Implementation of network_package.
 */
#include <memory>
#include <sstream>
#include <cstring>
#include "network_package.h"
#include "network_wrapper.h"
#include <cassert>

using namespace std;

//Static Member Initialization
int64_t NetPackage::last_group_id = 0;
int8_t NetPackage::security_code[5] = { 1, 3, 5, 7, 9 };

//Static Methods
/**
 * @brief Get new group id.
 *
 * @return Description.
 */
int NetPackage::get_new_group_id()
{
	return ++last_group_id;
}

/**
 * @brief Allowable ascii char.
 *
 * @param value Description.
 *
 * @return Description.
 */
bool NetPackage::allowable_ascii_char(int8_t value)
{
	// This is for security resasons.  Only \0
	//  and printable characters are allowed
	bool ret_val = false;
	if (value == 0 || (value >= 32 && value <= 126))
		ret_val = true;
	return ret_val;
}

/**
 * @brief Check string.
 *
 * @param data_src Description.
 * @param _size Description.
 *
 * @return Description.
 */
bool NetPackage::check_string(const int8_t *data_src, size_t _size)
{
	bool safe_data = true;
	for (size_t i = 0; i < _size; ++i)
	{
		if (!allowable_ascii_char(data_src[i]))
		{
			safe_data = false;
			return safe_data;
		}
	}
	return safe_data;
}

/**
 * @brief Get info txt.
 *
 * @return Description.
 */
string NetPackage::get_info_txt()
{
	string info_txt = extract_string(desc, DESC_LEN);
	info_txt.erase(std::find(info_txt.begin(), info_txt.end(), '\0'), info_txt.end());
    std::transform(info_txt.begin(), info_txt.end(), info_txt.begin(), ::tolower);
	return info_txt;
}

/**
 * @brief Check string.
 *
 * @param data_src Description.
 * @param index1 Description.
 * @param _size Description.
 *
 * @return Description.
 */
bool NetPackage::check_string(const vector<int8_t> &data_src, size_t index1, size_t _size)
{
	size_t index2 = min(index1 + _size, data_src.size());
	bool safe_data = check_string(&(data_src[index1]), index2 - index1);
	return safe_data;
}

/**
 * @brief Extract string.
 *
 * @param data_src Description.
 * @param _size Description.
 *
 * @return Description.
 */
string NetPackage::extract_string(const int8_t *data_src, size_t _size)
{
	vector<char> buf;
	// This is done to remove possible system dependencies on whether char/uchar
	// is use to represent a standard char
	for (size_t i = 0; i < _size; ++i)
	{
		buf.push_back(data_src[i]);
	}
	string ret_val(buf.begin(), buf.end());
	return ret_val;
}

/**
 * @brief Extract string.
 *
 * @param data_src Description.
 * @param index1 Description.
 * @param _size Description.
 *
 * @return Description.
 */
string NetPackage::extract_string(const vector<int8_t> &data_src, size_t index1, size_t _size)
{
	size_t index2 = min(index1 + _size, data_src.size());
	string  ret_val = extract_string(&(data_src[index1]), index2 - index1);
	return ret_val;
}

//template<class InputIterator>
//string NetPackage::extract_string(InputIterator first, InputIterator last)
//{
//	vector<char> buf;
//	while (first != last) {
//		buf.push_back(*first);
//		++first;
//	}
//	string ret_val(buf.begin(), buf.end());
//	return ret_val;
//}

template<class InputIterator>
/**
 * @brief Pack string.
 *
 * @param first Description.
 * @param last Description.
 *
 * @return Description.
 */
vector<int8_t> NetPackage::pack_string(InputIterator first, InputIterator last)
{
	vector<int8_t> buf;
	while (first != last) {
		buf.push_back(*first);
		++first;
	}
	return buf;
}

//Non static methods
/**
 * @brief Net package.
 *
 * @param _type Description.
 * @param _group Description.
 * @param _run_id Description.
 * @param desc_str Description.
 *
 * @return Description.
 */
NetPackage::NetPackage(PackType _type, int _group, int _run_id, const string &desc_str)
	: type(_type), group(_group), run_id(_run_id)
{
	memset(desc, '\0', DESC_LEN);
	int i = 0;
	int max_len = min(size_t(DESC_LEN - 1), desc_str.size());
	// This is done to remove possible system dependencies on whether char/uchar
	// is use to represent a standard char
	int i_desc = 0;
	for (int i = 0; i < max_len; ++i)
	{
		if (!allowable_ascii_char(desc_str[i]))
		{
		}
		else
		{
			desc[i_desc++] = desc_str[i];
		}
	}
	//strncpy(desc, desc_str.c_str(), DESC_LEN-1);
	data_len = 1;
	/*
	 * DEBUG_FAIL_FREEZE,FILE_WRKR2MSTR,FILE_MSTR2WRKR
	 */
	pack_strings = vector<std::string>({ "unkn", "ok", "confirm_ok", "ready", "req_rundir", "rundir", "req_linpack", "linpack", "par_names",
	"obs_names","start_run","run_finished","run_failed","run_killed","terminate","ping","req_kill","io_error","corrupt_mesg",
		"debug_loop","debug_freeze_on_fail","start_file_wrkr2mstr","cont_file_wrkr2mstr",
		// finish_file_wrkr2mstr was MISSING: this table is indexed by the enum value, so
		// pack_strings[FINISH_FILE_WRKR2MSTR] read past the end of the vector
		"finish_file_wrkr2mstr","req_partial","partial_obs"});
}
/**
 * @brief Reset.
 *
 * @param _type Description.
 * @param _group Description.
 * @param _run_id Description.
 * @param _desc Description.
 */
void NetPackage::reset(PackType _type, int _group, int _run_id, const string &_desc)
{
	type = _type;
	group = _group;
	run_id = _run_id;
	memset(desc, '\0', DESC_LEN);
	int max_len = min(size_t(DESC_LEN - 1), _desc.size());
	// This is done to remove possible system dependencies on whether char/uchar
	// is use to represent a standard char
	int i_desc = 0;
	for (int i = 0; i < max_len; ++i)
	{
		if (!allowable_ascii_char(_desc[i]))
		{
		}
		else
		{
			desc[i_desc++] = _desc[i];
		}
	}
	//strncpy(desc, _desc.c_str(), DESC_LEN-1);
	data.clear();
}

/**
 * @brief Send.
 *
 * @param sockfd Description.
 * @param data Description.
 * @param data_len_l Description.
 *
 * @return Description.
 */
std::pair<int,std::string> NetPackage::send(int sockfd, const void *data, int64_t data_len_l, panther_auth::Session* sess)
{
	if (sess != nullptr)
		return send_signed(sockfd, data, data_len_l, *sess);
	int n;

	// first send security code
	int64_t security_code_size = sizeof(security_code);
	int i = 0;
	n = w_sendall(sockfd, &security_code[0], &security_code_size);
	
	if (n < 1)
	{
		//cerr << "NetPackage::send error: could not send security code" << endl;
		return pair<int,string>(n,"NetPackage::send error: could not send security code");
	}
	int64_t buf_sz = 0;
	//calculate the size of buffer
	buf_sz += sizeof(buf_sz);
	buf_sz += sizeof(type);
	buf_sz += sizeof(group);
	buf_sz += sizeof(run_id);
	buf_sz += sizeof(desc);
	buf_sz += data_len_l;
	//pack information into buffer
	//unique_ptr<char[]> buf(new char[buf_sz]);
	vector<int8_t> buf;
	buf.resize(buf_sz, '\0');
	size_t i_start = 0;
	w_memcpy_s(&buf[i_start], buf_sz-i_start, &buf_sz, sizeof(buf_sz));
	i_start += sizeof(buf_sz);
	w_memcpy_s(&buf[i_start], buf_sz-i_start, &type, sizeof(type));
	i_start += sizeof(type);
	w_memcpy_s(&buf[i_start], buf_sz-i_start, &group, sizeof(group));
	i_start += sizeof(group);
	w_memcpy_s(&buf[i_start], buf_sz-i_start, &run_id, sizeof(run_id));
	i_start += sizeof(run_id);
	w_memcpy_s(&buf[i_start], buf_sz-i_start, desc, sizeof(desc));
	i_start += sizeof(desc);
	if (data_len_l > 0) {
		w_memcpy_s(&buf[i_start], buf_sz-i_start, data, data_len_l);
		i_start += data_len_l;
	}
	n = w_sendall(sockfd, buf.data(), &buf_sz);
	if (n < 1)
	{
		//cerr << "NetPackage::send error: could not send data" << endl;
		return pair<int,string> (n, "NetPackage::send error : could not send data");
	}
	if (i_start != buf_sz) {
		stringstream ss;
		ss << "NetPackage::send error: could only send" << i_start
			<< " out of " << buf_sz << "bytes" << endl;
		return pair<int, string>(-2, ss.str());
	}
	stringstream ss;
	ss << "sent " << buf_sz << " bytes";
	return pair<int,string>(n,ss.str());  // return -2 on corrupt send, -1 on failure, 0 closed connection or 1 on success
}

/**
 * @brief Recv.
 *
 * @param sockfd Description.
 *
 * @return Description.
 */
pair<int,string>  NetPackage::recv(int sockfd, panther_auth::Session* sess, int64_t max_buf_sz)
{
	if (sess != nullptr)
		return recv_signed(sockfd, *sess, max_buf_sz);
	long n;
	int64_t header_sz = 0;
	int64_t buf_sz = 0;
	size_t i_start = 0;
	int8_t rcv_security_code[5] = { 0, 0, 0, 0, 0 };
	int temp,temp1,temp2, sum;
	int64_t rcv_security_code_size = sizeof(rcv_security_code);
	bool corrupt_desc = false;
	stringstream ss;
	try{
		//get header (ie size, seq_id, id and name)
		header_sz = sizeof(buf_sz) + sizeof(type) + sizeof(group) + sizeof(run_id) + sizeof(desc);
		vector<int8_t> header_buf;
		header_buf.resize(header_sz, '\0');
		n = w_recvall(sockfd, &rcv_security_code[0], &rcv_security_code_size);
		//int security_cmp = memcmp(security_code, rcv_security_code, sizeof(security_code))
		if (n == -1)
		{
			return pair<int, string>(-1, "NetPackage::lost connection");
		}
		if (n == 0)
		{
			return pair<int, string>(0, "NetPackage::connection closed");
		}
		sum = 0;
		bool wrong_code = false;
		for (int i = 0; i < sizeof(security_code); i++)
		{
			temp1 = int(security_code[i]);
			temp2 = int(rcv_security_code[i]);
			sum = sum + temp2;
			if (temp1 != temp2)
			{
				wrong_code = true;
			}
		}
		if (sum == 0)
		{
			//cerr << "NetPackage::recv empty security code, terminating connection..." << endl;
			return pair<int,string> (-2, "NetPackage::recv empty security code");
		}
		if (wrong_code && memcmp(rcv_security_code, panther_auth::signed_code(), sizeof(rcv_security_code)) == 0)
		{
			return pair<int,string>(-2, "NetPackage::recv got a signed (hmac) message but this side has no panther_secret set - "
				"set the same panther_secret on the master and all agents, or on none");
		}
		if (wrong_code) //(security_cmp != 0)
		{
			// corrupt message; message did not originate from a PEST++ application
			//cerr << "NetPackage::recv wrong security code: ";
			//cerr << " raw value, int cast: ";
			ss.str("");
			ss << "NetPackage::recv wrong security code: ";
			for (int i = 0; i < sizeof(security_code); i++)
			{
				temp = int(rcv_security_code[i]);
				ss << temp << "; ";
			}
			//cerr << endl;
			n = -2;
			return pair<int,string> (n,ss.str());
		}

		n = w_recvall(sockfd, &header_buf[0], &header_sz);
		
		ss << "recv'd " << buf_sz << " bytes";
		if (n > 0 && header_sz != header_buf.size()) {
			// corrupt message; message not the correct length
			n = -2;
			ss.str("");
			ss << "NetPackage::recv error reading header: expected" << header_buf.size()
				<< " bytes, but received " << header_sz << "bytes" << endl;
		}
		else if (n > 0) {
			i_start = 0;
			w_memcpy_s(&buf_sz, sizeof(buf_sz), &header_buf[i_start], sizeof(buf_sz));
			i_start += sizeof(buf_sz);
			w_memcpy_s(&type, sizeof(type), &header_buf[i_start], sizeof(type));
			i_start += sizeof(type);
			w_memcpy_s(&group, sizeof(group), &header_buf[i_start], sizeof(group));
			i_start += sizeof(group);
			w_memcpy_s(&run_id, sizeof(run_id), &header_buf[i_start], sizeof(run_id));
			i_start += sizeof(run_id);
			//w_memcpy_s(&desc, sizeof(desc), &header_buf[i_start], sizeof(desc));
			// This is done to remove possible system dependencies on whether char/uchar
			// is use to represent a standard char
			for (int i = 0; i < DESC_LEN; ++i)
			{
				if (!allowable_ascii_char(header_buf[i_start + i]))
				{
					corrupt_desc = true;
					n = -2;
					ss.str("");
					ss << "non - ascii char in header buffer at position " << i << ", character code: " << int(header_buf[i_start + i]);
					return pair<int,string> (n,ss.str());
				}
				else
				{
					desc[i] = header_buf[i_start + i];
				}
			}
			i_start += sizeof(desc);
			desc[DESC_LEN - 1] = '\0';
			// the size comes off the network. too small and the data length goes negative;
			// too big and resize() below tries to allocate it all (and zero it) - a made-up
			// size of a terabyte gets this process killed for running out of memory
			if (buf_sz < header_sz)
			{
				ss.str("");
				ss << "NetPackage::recv message size " << buf_sz << " is smaller than the header (" << header_sz << " bytes)";
				return pair<int,string>(-2, ss.str());
			}
			if (buf_sz > max_buf_sz)
			{
				ss.str("");
				ss << "NetPackage::recv message size " << buf_sz << " bytes is over the limit of " << max_buf_sz
					<< " bytes for this run";
				return pair<int,string>(-2, ss.str());
			}
			//get data
			data_len = buf_sz - i_start;
			data.resize(data_len, '\0');
			if (data_len > 0) {
				n = w_recvall(sockfd, &data[0], &data_len);
				// a receive that failed (including panther_recv_timeout_secs running out) stays
				// a receive failure; only a short read on a good connection is a corrupt message
				if (n < 1)
				{
					ss.str("");
					ss << "NetPackage::recv error reading data: received " << data_len << " of " << buf_sz - header_sz << " bytes";
				}
				else if (data_len != buf_sz - header_sz)
				{
					n = -2;
					ss.str("");
					ss << "NetPackage::recv error reading data: expected" << buf_sz - header_sz
						<< " bytes, but received " << data_len << "bytes" << endl;
				}
			}
		}
		if (n > 1) { n = 1; }
	}
	catch (exception& e)
	{
		ss.str("");
		ss << "NetPackage::recv error: ";
		ss << e.what();
		n = -1;
	}
	catch (...)
	{
		ss.str("");
		ss << "uncaught exception in NetPackage::recv";
		n = -1;
	}
	return pair<int,string> (n,ss.str());  // -2 on corrupt read, -1 on failure, 0 on a close connection or 1 on success
}

// signed message layout (panther_secret set):
//   signed code (5) | header | header tag (16) | data | data tag (16)
// the header is the same fixed layout as the unsigned message. the header tag is checked
// before the size in the header is trusted, so a forged size can't make this side allocate
// or wait for an arbitrary amount of data. both tags cover this direction's message counter.
pair<int,string> NetPackage::send_signed(int sockfd, const void *data_ptr, int64_t data_len_l, panther_auth::Session& sess)
{
	if (!sess.active)
		return pair<int,string>(-2, "NetPackage::send: panther_secret is set but this connection has no hmac session");
	int64_t header_sz = sizeof(int64_t) + sizeof(type) + sizeof(group) + sizeof(run_id) + sizeof(desc);
	if (data_len_l < 0)
		data_len_l = 0;
	int64_t buf_sz = header_sz + data_len_l;
	vector<int8_t> header(header_sz, '\0');
	size_t i_start = 0;
	w_memcpy_s(&header[i_start], header_sz - i_start, &buf_sz, sizeof(buf_sz));
	i_start += sizeof(buf_sz);
	w_memcpy_s(&header[i_start], header_sz - i_start, &type, sizeof(type));
	i_start += sizeof(type);
	w_memcpy_s(&header[i_start], header_sz - i_start, &group, sizeof(group));
	i_start += sizeof(group);
	w_memcpy_s(&header[i_start], header_sz - i_start, &run_id, sizeof(run_id));
	i_start += sizeof(run_id);
	w_memcpy_s(&header[i_start], header_sz - i_start, desc, sizeof(desc));

	const uint8_t* hb = reinterpret_cast<const uint8_t*>(header.data());
	const uint8_t* db = reinterpret_cast<const uint8_t*>(data_ptr);
	panther_auth::Tag tag_h = panther_auth::message_tag(sess.k_send, sess.send_ctr, 'h', hb, size_t(header_sz));
	panther_auth::Tag tag_d = panther_auth::message_tag(sess.k_send, sess.send_ctr, 'd', db, size_t(data_len_l));

	vector<int8_t> buf;
	buf.reserve(panther_auth::code_len() + header_sz + 2 * tag_h.size() + data_len_l);
	buf.insert(buf.end(), panther_auth::signed_code(), panther_auth::signed_code() + panther_auth::code_len());
	buf.insert(buf.end(), header.begin(), header.end());
	buf.insert(buf.end(), tag_h.begin(), tag_h.end());
	if (data_len_l > 0)
		buf.insert(buf.end(), reinterpret_cast<const int8_t*>(data_ptr), reinterpret_cast<const int8_t*>(data_ptr) + data_len_l);
	buf.insert(buf.end(), tag_d.begin(), tag_d.end());

	int64_t total = int64_t(buf.size());
	int n = w_sendall(sockfd, buf.data(), &total);
	if (n < 1)
		return pair<int,string>(n, "NetPackage::send error: could not send signed message");
	if (total != int64_t(buf.size()))
	{
		stringstream ss;
		ss << "NetPackage::send error: could only send " << total << " out of " << buf.size() << " bytes";
		return pair<int,string>(-2, ss.str());
	}
	// only now: a send that failed keeps its counter, so a retry carries the same tags
	sess.send_ctr++;
	stringstream ss;
	ss << "sent " << buf.size() << " signed bytes";
	return pair<int,string>(1, ss.str());
}

pair<int,string> NetPackage::recv_signed(int sockfd, panther_auth::Session& sess, int64_t max_buf_sz)
{
	if (!sess.active)
		return pair<int,string>(-2, "NetPackage::recv: panther_secret is set but this connection has no hmac session");
	try
	{
		int8_t code[5] = { 0, 0, 0, 0, 0 };
		int64_t code_sz = sizeof(code);
		int n = w_recvall(sockfd, code, &code_sz);
		if (n == -1)
			return pair<int,string>(-1, "NetPackage::lost connection");
		if (n == 0)
			return pair<int,string>(0, "NetPackage::connection closed");
		if (memcmp(code, panther_auth::legacy_code(), sizeof(code)) == 0)
			return pair<int,string>(-2, "NetPackage::recv got an unsigned message but this side has panther_secret set - "
				"set the same panther_secret on the master and all agents, or on none");
		if (memcmp(code, panther_auth::signed_code(), sizeof(code)) != 0)
			return pair<int,string>(-2, "NetPackage::recv wrong security code on a signed connection");

		int64_t header_sz = sizeof(int64_t) + sizeof(type) + sizeof(group) + sizeof(run_id) + sizeof(desc);
		vector<int8_t> header(header_sz, '\0');
		int64_t got = header_sz;
		n = w_recvall(sockfd, header.data(), &got);
		if (n < 1 || got != header_sz)
			return pair<int,string>(n < 1 ? n : -2, "NetPackage::recv error reading signed header");
		panther_auth::Tag tag;
		int64_t tag_sz = int64_t(tag.size());
		n = w_recvall(sockfd, reinterpret_cast<int8_t*>(tag.data()), &tag_sz);
		if (n < 1 || tag_sz != int64_t(tag.size()))
			return pair<int,string>(n < 1 ? n : -2, "NetPackage::recv error reading header tag");
		panther_auth::Tag want = panther_auth::message_tag(sess.k_recv, sess.recv_ctr, 'h',
			reinterpret_cast<const uint8_t*>(header.data()), size_t(header_sz));
		if (!panther_auth::equal_ct(want.data(), tag.data(), tag.size()))
			return pair<int,string>(-2, "NetPackage::recv hmac check failed on the message header - "
				"the message was changed, replayed or arrived out of order");

		// the header is genuine from here on, so its size can be trusted
		int64_t buf_sz = 0;
		size_t i_start = 0;
		w_memcpy_s(&buf_sz, sizeof(buf_sz), &header[i_start], sizeof(buf_sz));
		i_start += sizeof(buf_sz);
		w_memcpy_s(&type, sizeof(type), &header[i_start], sizeof(type));
		i_start += sizeof(type);
		w_memcpy_s(&group, sizeof(group), &header[i_start], sizeof(group));
		i_start += sizeof(group);
		w_memcpy_s(&run_id, sizeof(run_id), &header[i_start], sizeof(run_id));
		i_start += sizeof(run_id);
		for (int i = 0; i < DESC_LEN; ++i)
		{
			if (!allowable_ascii_char(header[i_start + i]))
			{
				stringstream ss;
				ss << "non - ascii char in header buffer at position " << i << ", character code: " << int(header[i_start + i]);
				return pair<int,string>(-2, ss.str());
			}
			desc[i] = header[i_start + i];
		}
		desc[DESC_LEN - 1] = '\0';
		if (buf_sz < header_sz)
			return pair<int,string>(-2, "NetPackage::recv signed message has a size smaller than its header");
		// the header is genuine, but the agent that sent it could still be a bad one
		if (buf_sz > max_buf_sz)
		{
			stringstream ss;
			ss << "NetPackage::recv signed message size " << buf_sz << " bytes is over the limit of " << max_buf_sz
				<< " bytes for this run";
			return pair<int,string>(-2, ss.str());
		}

		data_len = buf_sz - header_sz;
		data.assign(size_t(data_len), '\0');
		if (data_len > 0)
		{
			int64_t want_len = data_len;
			n = w_recvall(sockfd, data.data(), &want_len);
			if (n < 1 || want_len != data_len)
				return pair<int,string>(n < 1 ? n : -2, "NetPackage::recv error reading signed data");
		}
		tag_sz = int64_t(tag.size());
		n = w_recvall(sockfd, reinterpret_cast<int8_t*>(tag.data()), &tag_sz);
		if (n < 1 || tag_sz != int64_t(tag.size()))
			return pair<int,string>(n < 1 ? n : -2, "NetPackage::recv error reading data tag");
		want = panther_auth::message_tag(sess.k_recv, sess.recv_ctr, 'd',
			reinterpret_cast<const uint8_t*>(data.data()), size_t(data_len));
		if (!panther_auth::equal_ct(want.data(), tag.data(), tag.size()))
			return pair<int,string>(-2, "NetPackage::recv hmac check failed on the message data - "
				"the message was changed, replayed or arrived out of order");
		sess.recv_ctr++;
		stringstream ss;
		ss << "recv'd " << buf_sz << " signed bytes";
		return pair<int,string>(1, ss.str());
	}
	catch (exception& e)
	{
		return pair<int,string>(-1, string("NetPackage::recv error: ") + e.what());
	}
}

/**
 * @brief Print header.
 *
 * @param fout Description.
 */
void NetPackage::print_header(std::ostream &fout)
{
	fout << "NetPackage: type = " << int(type) <<", group = " << group << ", run_id = " << run_id << ", description = " << desc <<
		", data package size = " << data.size() <<", pack type = " << type_name() << endl;
}

std::string NetPackage::type_name() const
{
	uint32_t i = static_cast<uint32_t>(type);
	if (i < pack_strings.size())
		return pack_strings[i];
	stringstream ss;
	ss << "unknown type " << i;
	return ss.str();
}


//template std::string NetPackage::extract_string< std::vector<int8_t>::iterator>(std::vector<int8_t>::iterator first, std::vector<int8_t>::iterator last);
template std::vector<int8_t> NetPackage::pack_string< std::string::iterator>(std::string::iterator first, std::string::iterator last);
template std::vector<int8_t> NetPackage::pack_string< std::string::const_iterator>(std::string::const_iterator first, std::string::const_iterator last);
