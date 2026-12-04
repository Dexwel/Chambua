# Chambua (Streamlit version)

Research prototype. Not validated for clinical or public health use.

## Deploy on Streamlit Community Cloud
1. Unzip. Create a new GitHub repository and upload everything inside the
   `chambua-streamlit` folder, including the hidden `.streamlit` folder.
2. Go to https://share.streamlit.io, sign in with GitHub and click **Create app**.
3. Choose the repository and branch. Main file path: `streamlit_app.py`.
4. Open **Advanced settings**. Choose Python 3.12. In **Secrets**, paste:

       LLM_API_KEY = "your-groq-key"
       LLM_BASE_URL = "https://api.groq.com/openai/v1"
       LLM_MODEL = "openai/gpt-oss-120b"

5. Click **Deploy**, then share the `.streamlit.app` link.

Without a key the app still works and writes a rule-based brief.

## Run on your own computer (Linux, WSL2 or macOS)
    pip install -r requirements.txt
    cp .streamlit/secrets.toml.example .streamlit/secrets.toml   # then add your key
    streamlit run streamlit_app.py

## Limits
Anyone with the link can run it and use your key's quota. Upload limit is 50 MB per file.
